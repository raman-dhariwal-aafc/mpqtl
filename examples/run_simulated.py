"""Minimal Python-API example: simulate a NAM population and run the full pipeline."""
from namagic import simulate
from namagic.pipeline import run_analysis

pop = simulate("nam", n=500, n_families=5, n_qtl=4, h2=0.5, seed=7)
run_analysis(pop, "y", "out_nam", methods=("hk-founder", "hk-snp"), nperm=500, n_sub=60, n_null=6, cv=True)
