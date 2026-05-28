"""OrthoDB REST API client.

Ported from dsRNA_pipeline/utils/orthodb.py with adaptations:
- fetch_fasta: no species filter (returns all organisms)
- find_cluster_for_gene: takes gene_name only (no gene_id)
"""
from typing import Optional

import httpx
from loguru import logger

ORTHODB_BASE_URL = "https://data.orthodb.org/current"


def fetch_orthodb_data(endpoint: str, params: dict) -> Optional[dict]:
    """GET {ORTHODB_BASE_URL}/{endpoint}?{params} → parsed JSON, or None on error."""
    url = f"{ORTHODB_BASE_URL}/{endpoint}"
    try:
        with httpx.Client(timeout=30.0) as client:
            response = client.get(url, params=params)
            response.raise_for_status()
            return response.json()
    except Exception as e:
        logger.error(f"OrthoDB request failed [{url}]: {e}")
        return None


def fetch_fasta(cluster_id: str, seq_type: str = "cds") -> Optional[str]:
    """Fetch all CDS sequences for a cluster (all organisms).

    Args:
        cluster_id: OrthoDB cluster ID (e.g. "6656at6656").
        seq_type: "cds" or "protein".

    Returns:
        Raw FASTA text, or None on error.
    """
    url = f"{ORTHODB_BASE_URL}/fasta"
    params = {"id": cluster_id, "seqtype": seq_type}
    try:
        with httpx.Client(timeout=120.0) as client:
            response = client.get(url, params=params)
            response.raise_for_status()
            return response.text
    except Exception as e:
        logger.error(f"FASTA fetch failed [cluster={cluster_id}]: {e}")
        return None


def find_cluster_for_gene(gene_name: str, taxon: str = "6656") -> Optional[str]:
    """Find the OrthoDB cluster ID for a gene name.

    Two-tier search: first with taxon-level filter, then broader search.

    Args:
        gene_name: Gene name as it appears in gene_ids.txt (e.g. "26S proteasome regulatory subunit 10B").
        taxon: OrthoDB taxon ID for level filter (default "6656" = Arthropoda).

    Returns:
        Cluster ID string, or None if not found.
    """
    search_data = fetch_orthodb_data("search", {"query": gene_name, "level": taxon})
    if not search_data or not search_data.get("data"):
        logger.debug(f"Taxon-filtered search for '{gene_name}' returned no data; trying broad search")
        search_data = fetch_orthodb_data("search", {"query": gene_name})

    if not search_data or not search_data.get("data"):
        logger.warning(f"No OrthoDB cluster found for '{gene_name}'")
        return None

    # Handle "bigdata" response (large result set)
    if search_data.get("bigdata"):
        for entry in search_data["bigdata"]:
            cluster_id = entry.get("id")
            if cluster_id and f"at{taxon}" in cluster_id:
                return cluster_id
        if search_data["bigdata"]:
            return search_data["bigdata"][0].get("id")
        return None

    data = search_data["data"]
    if not data:
        return None

    first = data[0]
    if isinstance(first, dict):
        return first.get("id")
    return str(first)
