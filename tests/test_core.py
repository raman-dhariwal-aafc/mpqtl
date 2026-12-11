import numpy as np, pytest, tempfile
from namagic import simulate, scan, multi_qtl, Population, read_qtl2
from namagic.simulate import reconstruction_accuracy
from namagic.io import write_qtl2
from namagic.hmm import reconstruct
from namagic.finemap import bayes_interval, lod_support_interval


@pytest.fixture(scope="module", params=["magic", "nam"])
def pop(request):
    return simulate(request.param, n=300, seed=11, h2=0.6, n_qtl=3)


def test_probabilities_valid(pop):
    assert pop.validate()
    assert reconstruction_accuracy(pop) > 0.85


def test_hmm_perfect_data_is_perfect():
    p = simulate("magic", n=100, seed=2, snp_error=0, missing=0, spacing=1.0)
    assert reconstruction_accuracy(p) > 0.9


def test_scan_finds_true_qtl_and_no_ghosts(pop):
    cov = ["family"] if pop.kind == "nam" else None
    st = pop.groups.values if pop.kind == "nam" else None
    r = scan(pop, "y", covar_cols=cov, nperm=200, strata=st)
    q = multi_qtl(pop, "y", r.thresholds[0.05], covar_cols=cov, strata=st)
    hits = sum(any(t["chr"] == c and abs(t["cM"] - m) <= 10 for c, m in zip(q.chr, q.cM)) for t in pop.truth)
    assert hits >= 2 and len(q) <= len(pop.truth) + 1


def test_null_phenotype_rarely_significant():
    p = simulate("magic", n=300, seed=5, h2=0.6)
    rng = np.random.default_rng(0); p.pheno = p.pheno.copy(); p.pheno["y"] = rng.normal(size=p.n)
    fp = 0
    for s in range(15):
        p.pheno["y"] = np.random.default_rng(s).normal(size=p.n)
        r = scan(p, "y", nperm=100, seed=s); fp += r.lod.max() > r.thresholds[0.05]
    assert fp <= 4   # nominal 5% of 15 ~ 0.75; generous bound for a small test


def test_lmm_runs_and_agrees_on_top_peak():
    p = simulate("magic", n=200, seed=3)
    a = scan(p, "y", "hk"); b = scan(p, "y", "lmm")
    assert p.chrom[a.lod.argmax()] == p.chrom[b.lod.argmax()]


def test_save_load_roundtrip(pop):
    with tempfile.TemporaryDirectory() as d:
        pop.save(d); q = Population.load(d)
    assert np.allclose(q.probs, pop.probs) and list(q.pheno.index) == list(pop.pheno.index)


def test_qtl2_roundtrip():
    p = simulate("magic", n=150, seed=4)
    with tempfile.TemporaryDirectory() as d:
        q = read_qtl2(write_qtl2(p, d), kind="magic")
    assert q.probs.shape == p.probs.shape
    assert (q.probs.argmax(2) == p.probs.argmax(2)).mean() > 0.95


def test_intervals():
    cm = np.arange(0, 100, 2.0); lod = 10 - 0.05 * (cm - 40) ** 2 / 4
    lo, hi = lod_support_interval(lod, cm, 20, 1.5); assert lo < 40 < hi
    blo, bhi = bayes_interval(lod, cm, 0.95); assert blo <= 40 <= bhi


def test_stability_frequency_is_a_probability():
    from namagic import stability_selection
    p = simulate("magic", n=200, seed=8, h2=0.7, n_qtl=4)
    r = scan(p, "y", nperm=100)
    st = stability_selection(p, "y", r.thresholds[0.05], n_sub=8, n_null=1, n_sub_null=3)
    assert st.freq.max() <= 1.0 + 1e-9 and st.null_max.max() <= 1.0 + 1e-9


def test_pve_matches_simulated_truth():
    from namagic import pve_table
    p = simulate("magic", n=500, seed=21, h2=0.6, n_qtl=3)
    cov = None
    r = scan(p, "y", nperm=100); q = multi_qtl(p, "y", r.thresholds[0.05])
    t = pve_table(p, "y", q)
    total = t[t.QTL.str.startswith("ALL")].partial_pve.iloc[0]
    assert abs(total - 0.6) < 0.12            # adjusted total close to simulated heritability


def test_pve_by_family_nam():
    from namagic import pve_table
    p = simulate("nam", n=500, n_families=5, seed=9, h2=0.6, qtl_mode="shared")
    r = scan(p, "y", covar_cols=["family"], nperm=100, strata=p.groups.values)
    q = multi_qtl(p, "y", r.thresholds[0.05], covar_cols=["family"], strata=p.groups.values)
    t = pve_table(p, "y", q, covar_cols=["family"])
    assert t.scope.nunique() == 6 and (t.partial_pve.notna()).all()


def test_pairwise_scan_finds_planted_pair_and_is_calibrated():
    from namagic import pairwise_scan
    p = simulate("magic", n=500, n_qtl=2, n_epi=1, h2=0.6, seed=3, epi_sd=1.0)
    pw = pairwise_scan(p, "y")
    e = p.meta["truth_epi"][0]
    top = pw.iloc[0]
    ok = {(top.chr1, top.chr2), (top.chr2, top.chr1)} >= {(e["chr1"], e["chr2"])} or (top.chr1, top.chr2) in [(e["chr1"], e["chr2"]), (e["chr2"], e["chr1"])]
    assert ok and top.p_bonf < 0.05
    null = simulate("magic", n=300, n_qtl=3, seed=4)
    assert (pairwise_scan(null, "y", grid_cM=20).p < 0.05).mean() < 0.12


def test_qtl_interactions_runs():
    from namagic.epistasis import qtl_interactions
    p = simulate("magic", n=300, n_qtl=3, n_epi=1, seed=6)
    r = scan(p, "y", nperm=50); q = multi_qtl(p, "y", r.thresholds[0.05], refine=False)
    d = qtl_interactions(p, "y", q["index"])
    assert (len(q) < 2) or (len(d) > 0 and d.p.between(0, 1).all())


def test_combine_populations():
    from namagic import combine
    a = simulate("nam", n=120, n_families=1, seed=1); b = simulate("nam", n=120, n_families=1, seed=2)
    a.founders = ["Common", "Donor1"]; b.founders = ["Common", "Donor2"]
    c = combine([a, b], ["A", "B"])
    assert c.validate() and c.K == 3 and c.n == 240 and c.groups.nunique() == 2


def test_hmm_ml_fit_recovers_scale():
    from namagic.hmm import fit_hmm_params
    p = simulate("magic", n=150, seed=5, breakpoints=4.0)
    sw, eps, _ = fit_hmm_params(p.line_snp, p.founder_snp, p.chrom, p.cm, switch_grid=(1, 2, 4, 8, 16), eps_grid=(0.005, 0.02, 0.05))
    assert 2 <= sw <= 8


def test_physical_map_import_records_units():
    import tempfile, os, warnings
    from namagic.io import write_qtl2, from_tables
    p = simulate("magic", n=120, seed=7)
    with tempfile.TemporaryDirectory() as d:
        write_qtl2(p, d); mp = open(os.path.join(d, "sim_gmap.csv")).read()
        open(os.path.join(d, "mb.csv"), "w").write(mp)   # column 'pos' interpreted as Mb
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            q = from_tables(os.path.join(d, "sim_geno.csv"), os.path.join(d, "sim_founder_geno.csv"), os.path.join(d, "mb.csv"),
                            os.path.join(d, "sim_pheno.csv"), map_units="Mb", cm_per_mb=2.0)
    assert q.meta["map_units"] == "Mb" and "Mb" in q.markers and abs(q.markers.cM.max() - 2 * q.markers.Mb.max()) < 1e-6


@pytest.mark.parametrize("kind,enc", [("magic", "founder"), ("nam", "founder"), ("magic", "snp")])
def test_fast_multi_qtl_equals_reference(kind, enc):
    p = simulate(kind, n=300, seed=31, h2=0.6, n_qtl=4)
    cov = ["family"] if kind == "nam" else None; st = p.groups.values if kind == "nam" else None
    thr = scan(p, "y", encoding=enc, covar_cols=cov, nperm=60, strata=st).thresholds[0.05]
    a = multi_qtl(p, "y", thr, encoding=enc, covar_cols=cov, strata=st, fast=True)
    b = multi_qtl(p, "y", thr, encoding=enc, covar_cols=cov, strata=st, fast=False)
    assert list(a["index"]) == list(b["index"])
    assert np.allclose(a.LOD, b.LOD, atol=2e-3) and np.allclose(a.lod_lo, b.lod_lo) and np.allclose(a.bayes_hi, b.bayes_hi)


def test_lmm_only_chr_matches_full():
    p = simulate("magic", n=200, seed=3)
    from namagic.scan import Scanner
    full, _ = Scanner(p, "y", "lmm").lod()
    c = list(p.chr_slices())[2]
    part, _ = Scanner(p, "y", "lmm", only_chr=c).lod()
    sl = p.chr_slices()[c]
    assert np.allclose(full[sl], part[sl], atol=1e-6)


# ---------------- annotation ----------------
GFF_TAIR = ("##gff-version 3\nChr1\tAraport11\tgene\t3631\t5899\t.\t+\t.\tID=AT1G01010;Name=NAC001;Note=NAC domain containing protein 1;locus_type=protein_coding\n"
            "Chr1\tAraport11\tmRNA\t3631\t5899\t.\t+\t.\tID=AT1G01010.1;Parent=AT1G01010\n"
            "Chr1\tAraport11\tgene\t6788\t9130\t.\t-\t.\tID=AT1G01020;Note=ARV1%20family%20protein\n"
            "Chr2\tAraport11\tgene\t1000\t3000\t.\t+\t.\tID=AT2G01000\n")
GFF_ENS = ("1\tensembl\tgene\t100\t900\t.\t+\t.\tID=gene:TraesCS1A02G000100;biotype=protein_coding;description=Kinase [Source:UniProt]\n"
           "chr1B\tx\tgene\t50\t500\t.\t-\t.\tID=gene-LOC123;product=putative protein\n")


def test_gff_parsing_formats_and_gzip():
    import gzip
    from namagic.annotate import read_gff
    g = read_gff(GFF_TAIR)
    assert list(g.gene_id) == ["AT1G01010", "AT1G01020", "AT2G01000"] and g.chr.tolist() == ["1", "1", "2"]
    assert g.description[1] == "ARV1 family protein" and g.name[0] == "NAC001"
    e = read_gff(gzip.compress(GFF_ENS.encode()))
    assert set(e.gene_id) == {"TraesCS1A02G000100", "LOC123"} and set(e.chr) == {"1", "1B"}
    assert "Kinase" in e.description.iloc[0]


def test_functional_table_transcript_ids_and_go():
    from namagic.annotate import Annotation
    func = "transcript\tdescription\tGO\nAT1G01010.1\tNAC protein\tGO:0003700;GO:0006355\nAT1G01010.2\t\tGO:0005634\nAT1G01020.1\tARV1\tGO:0016020\n"
    a = Annotation.from_files(GFF_TAIR, func)
    assert a.terms["go"]["AT1G01010"] == {"GO:0003700", "GO:0006355", "GO:0005634"}
    assert a.summary()["genes_with_terms"]["go"] == 2


def test_interval_mapping_and_planted_enrichment():
    import pandas as pd
    from namagic.annotate import simulate_annotation, qtl_physical_intervals, genes_in_intervals, enrichment, interval_summary
    p = simulate("magic", n=300, seed=12, h2=0.7, n_qtl=4)
    ann = simulate_annotation(p, seed=1)
    t = p.truth                                           # intervals centred on the true QTL (+-1 cM)
    q = pd.DataFrame({"chr": [x["chr"] for x in t], "marker": [x["marker"] for x in t], "index": [x["index"] for x in t],
                      "cM": [x["cM"] for x in t], "LOD": 10.0, "lod_lo": [x["cM"] - 1 for x in t], "lod_hi": [x["cM"] + 1 for x in t]})
    iv = qtl_physical_intervals(p, q)
    assert ((iv.end_bp - iv.start_bp) > 0).all()
    genes = genes_in_intervals(ann, iv, keywords=["flowering"])
    assert genes.keyword_hits.str.contains("flowering").sum() >= 4          # one planted gene per QTL
    assert (interval_summary(iv, genes).genes > 0).all()
    en = enrichment(ann, iv, n_perm=4000)
    assert en.iloc[0].term == "GO:9999999" and en.iloc[0].q_perm < 0.15 and en.iloc[0].q_fisher < 0.05


def test_called_intervals_map_to_genes():
    from namagic.annotate import simulate_annotation, qtl_physical_intervals, genes_in_intervals
    p = simulate("magic", n=300, seed=12, h2=0.7, n_qtl=3)
    r = scan(p, "y", nperm=100); q = multi_qtl(p, "y", r.thresholds[0.05])
    genes = genes_in_intervals(simulate_annotation(p, seed=1), qtl_physical_intervals(p, q))
    assert len(genes) > 0 and genes.distance_to_peak_kb.min() >= 0


def test_enrichment_null_is_not_inflated():
    from namagic.annotate import simulate_annotation, qtl_physical_intervals, enrichment
    p = simulate("magic", n=300, seed=3, n_qtl=3)
    ann = simulate_annotation(p, plant=False, seed=2)
    rng = np.random.default_rng(0); hits = 0
    for k in range(20):
        fake = p.markers[p.markers.cM > 20].sample(3, random_state=k)
        import pandas as pd
        q = pd.DataFrame({"chr": fake.chr.values, "marker": fake.marker.values, "index": fake.index.values, "cM": fake.cM.values, "LOD": 5.0,
                          "lod_lo": fake.cM.values - 5, "lod_hi": fake.cM.values + 5})
        en = enrichment(ann, qtl_physical_intervals(p, q), n_perm=200, seed=k)
        hits += int(len(en) > 0 and en.q_perm.min() < 0.05)
    assert hits <= 4


def test_cm_map_with_physical_column_keeps_mb():
    import tempfile, os
    from namagic.io import write_qtl2, from_tables
    p = simulate("magic", n=100, seed=7)
    with tempfile.TemporaryDirectory() as d:
        write_qtl2(p, d)
        m = open(os.path.join(d, "sim_gmap.csv")).read().splitlines()
        out = [m[0].replace("pos", "cM") + ",bp"] + [f"{l},{int(float(l.split(',')[2]) * 250000)}" for l in m[1:]]
        open(os.path.join(d, "m2.csv"), "w").write("\n".join(out))
        q = from_tables(os.path.join(d, "sim_geno.csv"), os.path.join(d, "sim_founder_geno.csv"), os.path.join(d, "m2.csv"), os.path.join(d, "sim_pheno.csv"))
    assert "Mb" in q.markers and abs(q.markers.Mb.max() - q.markers.cM.max() / 4) < 0.01


# ---------------- input formats / conversion ----------------
def _agree(pop, q):
    idx = [list(pop.markers.marker).index(m) for m in q.markers.marker]
    return (q.probs.argmax(2) == pop.true_founder[:, idx]).mean()


@pytest.mark.parametrize("kind,style,fmt", [("nam", "calls", "single"), ("nam", "calls", "double"), ("nam", "calls", "symbolic"),
                                            ("magic", "calls", "single"), ("nam", "parent_ab", "single")])
def test_every_input_format_recovers_haplotypes(kind, style, fmt):
    import tempfile, os
    from namagic.datasets import write_example
    from namagic.io import from_tables, from_parent_coded
    with tempfile.TemporaryDirectory() as d:
        pop = write_example(kind, style, d, n=120, seed=3, fmt=fmt, n_chr=2, chr_len=100, spacing=2)
        j = lambda f: os.path.join(d, f)
        if style == "calls":
            kw = dict(groups=j("groups.csv"), families=j("families.csv"), allowed_by_group=True) if kind == "nam" else {}
            q = from_tables(j("geno.csv"), j("founders.csv"), j("map.csv"), j("pheno.csv"), kind=kind, **kw)
        else:
            q = from_parent_coded(j("geno.csv"), j("map.csv"), j("pheno.csv"), j("groups.csv"), j("families.csv"))
    assert q.validate() and _agree(pop, q) > (0.97 if kind == "nam" else 0.85)


def test_converter_anchors_A_to_first_founder_and_flags():
    import pandas as pd
    from namagic.convert import convert_calls
    cols = ["m1", "m2", "m3", "m4"]
    F = pd.DataFrame([["G", "A", "C", "A"], ["A", "A", "T", "T"]], index=["Common", "D1"], columns=cols)
    L = pd.DataFrame([["G", "A", "C", "T"], ["AA", "N", "TT", "R"], ["GG", "A", "T", "A"]], index=["a", "b", "c"], columns=cols)
    c = convert_calls(L, F)
    assert c.founders[0].tolist() == [0, 0, 0, 0] and c.founders[1].tolist() == [1, 0, 1, 1]
    assert c.lines[1].tolist() == [1, -1, 1, -1]            # AA -> B, N -> missing, TT -> B, R (het) -> missing
    t = c.table.set_index("marker")
    assert "not_polymorphic_in_founders" in t.loc["m2", "flags"] and "strand_ambiguous" in t.loc["m4", "flags"]
    assert t.loc["m1", "allele_A"] == "G" and t.loc["m1", "allele_B"] == "A"


def test_numeric_and_vcf_like_codes():
    import pandas as pd
    from namagic.convert import convert_calls
    F = pd.DataFrame([["0/0", "1/1"], ["1/1", "1/1"]], index=["P1", "P2"], columns=["m1", "m2"])
    L = pd.DataFrame([["0/0", "./."], ["1/1", "0/1"]], index=["a", "b"], columns=["m1", "m2"])
    c = convert_calls(L, F)
    assert c.lines.tolist() == [[0, -1], [1, -1]] and c.founders[:, 0].tolist() == [0, 1]


def test_common_encoding_runs_and_wins_for_shared_allele():
    p = simulate("nam", n=300, n_families=5, qtl_mode="shared", noise_sd=1.0, n_qtl=2, seed=15)
    a = scan(p, "y", encoding="common", covar_cols=["family"], nperm=60, strata=p.groups.values)
    b = scan(p, "y", encoding="founder", covar_cols=["family"], nperm=60, strata=p.groups.values)
    assert a.lod.max() > b.lod.max() - 3 and a.thresholds[0.05] < b.thresholds[0.05]      # 1 df -> lower threshold


def test_ab_export_and_convert_files_roundtrip():
    import tempfile, os
    from namagic.datasets import write_example
    from namagic.io import convert_files, from_tables, from_parent_coded
    with tempfile.TemporaryDirectory() as d, tempfile.TemporaryDirectory() as o:
        write_example("nam", "calls", d, n=120, seed=5, fmt="double", n_chr=2, chr_len=80, spacing=2)
        j = lambda f: os.path.join(d, f)
        s = convert_files(j("geno.csv"), j("founders.csv"), j("map.csv"), o, j("groups.csv"), j("families.csv"))
        assert len(s["family_files"]) == 3 and os.path.exists(os.path.join(o, "allele_map.csv"))
        import pandas as pd
        fam = pd.read_csv(os.path.join(o, "genotypes_AB_family_fam1.csv"), index_col=0)
        assert set(fam.values.ravel()) <= {"A", "B", "-"} and fam.shape[1] < 100
    # export from a Population and check allele map persistence
    with tempfile.TemporaryDirectory() as d, tempfile.TemporaryDirectory() as o:
        write_example("magic", "calls", d, n=100, seed=6, n_chr=2, chr_len=80, spacing=2)
        j = lambda f: os.path.join(d, f)
        q = from_tables(j("geno.csv"), j("founders.csv"), j("map.csv"), j("pheno.csv"), kind="magic")
        q.save(o); from namagic import Population; r = Population.load(o)
        assert r.allele_map is not None and len(r.allele_map) == q.m


def test_merge_family_files_roundtrip():
    import tempfile, os
    from namagic.datasets import write_example
    from namagic.io import convert_files, merge_family_files, from_parent_coded, from_tables
    with tempfile.TemporaryDirectory() as d, tempfile.TemporaryDirectory() as o, tempfile.TemporaryDirectory() as m:
        pop = write_example("nam", "calls", d, n=150, seed=8, fmt="single", n_chr=2, chr_len=100, spacing=2)
        j = lambda f: os.path.join(d, f)
        convert_files(j("geno.csv"), j("founders.csv"), j("map.csv"), o, j("groups.csv"), j("families.csv"))
        specs = [(f"fam{i}", os.path.join(o, f"genotypes_AB_family_fam{i}.csv"), "Common", f"F{i}") for i in (1, 2, 3)]
        s = merge_family_files(specs, m)
        assert s["families"] == 3 and s["lines"] == 150
        q = from_parent_coded(os.path.join(m, "geno.csv"), j("map.csv"), j("pheno.csv"), os.path.join(m, "groups.csv"), os.path.join(m, "families.csv"))
    idx = [list(pop.markers.marker).index(x) for x in q.markers.marker]
    assert (q.probs.argmax(2) == pop.true_founder[:, idx]).mean() > 0.95


def test_exports_zip_summary_parameters_and_figures():
    import tempfile, zipfile, json, os
    import pandas as pd
    from namagic.pipeline import run_analysis
    p = simulate("magic", n=200, seed=21, n_qtl=2, h2=0.7)
    with tempfile.TemporaryDirectory() as d:
        r = run_analysis(p, "y", d, methods=("hk-founder", "hk-common"), nperm=60, n_sub=3, n_null=0, n_sub_null=1, offline_copy=True, fig_format="svg", log=lambda m: None)
        z = zipfile.ZipFile(r["zip"]); names = z.namelist()
        root = "namagic_results_y/"
        for need in ("README_results.txt", "parameters_y.json", "report_y.html", "report_y_offline.html", "tables/qtl_summary_y.csv", "tables/scan_y_hk-founder.csv"):
            assert root + need in names, need
        assert sum(n.startswith(root + "figures/") for n in names) >= 5
        s = pd.read_csv(os.path.join(d, "qtl_summary_y.csv"))
        for col in ("method", "chr", "marker", "position_cM", "LOD_conditional", "ci_1.5LOD_low_cM", "bayes95_high_cM", "resample_inclusion", "partial_PVE_combined"):
            assert col in s.columns, col
        assert set(s.method) <= {"hk-founder", "hk-common"} and s.partial_PVE_combined.notna().any()
        par = json.load(open(os.path.join(d, "parameters_y.json")))
        assert par["software"] == "Namagic" and "permutation_thresholds_LOD" in par
        assert os.path.getsize(os.path.join(d, "report_y_offline.html")) > 3 * os.path.getsize(os.path.join(d, "report_y.html"))
        assert '"format": "svg"' in open(os.path.join(d, "report_y.html")).read()
        assert all(f.endswith(".html") and len(f) < 70 for f in os.listdir(os.path.join(d, "figures")))
