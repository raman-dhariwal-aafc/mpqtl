"""namagic: multi-parent population QTL mapping (NAM / MAGIC)."""
from .popgen import Population
from .simulate import simulate
from .scan import Scanner, scan, ScanResult, find_peaks, multi_qtl
from .select import stability_selection, nested_cv
from .finemap import founder_effects, cosegregation_blocks
from .io import from_tables, read_qtl2
from .variance import pve, pve_table
from .epistasis import pairwise_scan
from .combine import combine
from .annotate import Annotation, simulate_annotation
__version__ = "0.5.1"
