"""Domain dataclasses for the on-target dsRNA pipeline."""
from dataclasses import dataclass


@dataclass
class Gene:
    """A target gene read from gene_ids.txt."""
    name: str
    tc_id: str | None = None
    ib_id: str | None = None


@dataclass
class WindowResult:
    """Best sliding-window result for one scoring metric."""
    gene: str
    window_size: int
    window_start: int
    metric_value: float
    metric_name: str  # "avg_rank", "good_density", "recip_rank_sum"
