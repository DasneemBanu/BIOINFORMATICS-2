import json
import time
from datetime import date
from pathlib import Path

import pandas as pd
import requests

STRING_BASE = "https://string-db.org/api/json"
UNIPROT_SEARCH = "https://rest.uniprot.org/uniprotkb/search"

SPECIES_TAX_IDS = {
    "human": 9606,
    "mouse": 10090,
    "rat": 10116,
    "bovine": 9913,
    "chicken": 9031,
    "african_clawed_frog": 8355,
    "zebrafish": 7955,
    "fruit_fly": 7227,
}


def retrieve_ppi_string(
    target_protein: str,
    species: int = 9606,
    min_score: float = 0.7,
    limit: int = 500,
    caller_identity: str = "secb3103_rac1_app",
) -> tuple[pd.DataFrame, list[dict]]:
    #Return human STRING interaction partners (>= min_score, highest first) and raw JSON.
    url = f"{STRING_BASE}/interaction_partners"
    params = {
        "identifiers": target_protein,
        "species": species,
        "required_score": int(round(min_score * 1000)),
        "limit": limit,
        "caller_identity": caller_identity,
    }
    resp = requests.get(url, params=params, timeout=30)
    resp.raise_for_status()
    time.sleep(1)

    raw_items = resp.json()
    df = pd.DataFrame(raw_items)
    if df.empty:
        return df, raw_items

    df = df[df["score"] >= min_score].copy()
    df = df.sort_values("score", ascending=False, kind="mergesort").reset_index(drop=True)
    return df, raw_items


def fetch_reviewed_uniprot_by_gene(gene_name: str, tax_id: int) -> tuple[list[dict], list[dict]]:
    #Fetch reviewed UniProt entries for exact gene name in one species plus raw results.
    query = f"(gene_exact:{gene_name}) AND (taxonomy_id:{tax_id}) AND (reviewed:true)"
    params = {
        "query": query,
        "format": "json",
        "size": 25,
        "fields": "accession,gene_primary,organism_name,sequence,length",
    }
    resp = requests.get(UNIPROT_SEARCH, params=params, timeout=30)
    resp.raise_for_status()
    time.sleep(0.5)

    raw_results = resp.json().get("results", [])
    parsed = []
    for item in raw_results:
        seq = item.get("sequence", {}).get("value", "")
        length = item.get("sequence", {}).get("length", len(seq))
        parsed.append(
            {
                "accession": item.get("primaryAccession"),
                "gene": gene_name,
                "tax_id": tax_id,
                "organism": item.get("organism", {}).get("scientificName"),
                "sequence": seq,
                "length": length,
            }
        )
    return parsed, raw_results


def get_valid_family_sequences(
    gene_name: str, max_human_len: int = 1000
) -> tuple[dict[str, list[dict]], dict[str, list[dict]]] | None:
    #Keep gene_name if it has reviewed UniProt entries in >= 3 of the 8 species and at least one human entry with length <= max_human_len. Returns (filtered_by_species, raw_by_species) or None.

    by_species: dict[str, list[dict]] = {}
    raw_by_species: dict[str, list[dict]] = {}

    for sp_name, tax_id in SPECIES_TAX_IDS.items():
        entries, raw_entries = fetch_reviewed_uniprot_by_gene(gene_name, tax_id)
        if entries:
            by_species[sp_name] = entries
            raw_by_species[sp_name] = raw_entries

    if "human" not in by_species:
        return None

    valid_human = [
        e for e in by_species["human"]
        if e["length"] is not None and e["length"] <= max_human_len
    ]
    if not valid_human:
        return None
    by_species["human"] = valid_human

    if len(by_species) < 3:
        return None

    return by_species, raw_by_species


def retrieve_network_string(
    proteins: list[str],
    species: int = 9606,
    min_score: float = 0.7,
    caller_identity: str = "secb3103_rac1_app",
) -> tuple[pd.DataFrame, list[dict]]:
    #Retrieve all STRING interactions among proteins at min_score plus raw JSON.
    url = f"{STRING_BASE}/network"
    params = {
        "identifiers": "\r".join(proteins),
        "species": species,
        "required_score": int(round(min_score * 1000)),
        "caller_identity": caller_identity,
    }
    resp = requests.get(url, params=params, timeout=30)
    resp.raise_for_status()
    time.sleep(1)

    raw_items = resp.json()
    df = pd.DataFrame(raw_items)
    if not df.empty and "score" in df.columns:
        df = df[df["score"] >= min_score].reset_index(drop=True)
    return df, raw_items


def build_and_cache_rac1_dataset(
    cache_dir: str | Path = "data/cache", target_partners: int = 20
) -> dict:
    #Run Task 1 for seed RAC1 and save processed and raw responses with retrieval date.
    cache_path = Path(cache_dir)
    cache_path.mkdir(parents=True, exist_ok=True)
    fetch_date = date.today().isoformat()
    raw_dir = cache_path / f"raw_{fetch_date}"
    raw_dir.mkdir(parents=True, exist_ok=True)

    seed = "RAC1"
    partners_df, raw_partners = retrieve_ppi_string(seed, species=9606, min_score=0.7)

    selected_partners: list[str] = []
    families: dict[str, dict[str, list[dict]]] = {}
    raw_uniprot: dict[str, dict[str, list[dict]]] = {}

    seed_result = get_valid_family_sequences(seed, max_human_len=1000)
    if seed_result is None:
        raise RuntimeError("Seed protein RAC1 did not pass the UniProt filter.")
    families[seed], raw_uniprot[seed] = seed_result

    seen = {seed.upper()}
    for _, row in partners_df.iterrows():
        candidate = str(row.get("preferredName_B", "")).strip()
        if not candidate or candidate.upper() == seed.upper():
            candidate = str(row.get("preferredName_A", "")).strip()
        if not candidate or candidate.upper() in seen:
            continue
        seen.add(candidate.upper())

        result = get_valid_family_sequences(candidate, max_human_len=1000)
        if result is not None:
            selected_partners.append(candidate)
            families[candidate], raw_uniprot[candidate] = result
            if len(selected_partners) >= target_partners:
                break

    twenty_one_proteins = [seed] + selected_partners
    network_df, raw_network = retrieve_network_string(
        twenty_one_proteins, species=9606, min_score=0.7
    )

    payload_meta = {
        "seed_protein": seed,
        "retrieval_date": fetch_date,
        "min_score": 0.7,
        "selected_21_proteins": twenty_one_proteins,
        "partner_count": len(selected_partners),
    }

    partners_df.to_csv(cache_path / "rac1_raw_partners.csv", index=False)
    network_df.to_csv(cache_path / "rac1_21_network.csv", index=False)

    with open(cache_path / "rac1_families.json", "w", encoding="utf-8") as f:
        json.dump(families, f, indent=2)
    with open(cache_path / "metadata.json", "w", encoding="utf-8") as f:
        json.dump(payload_meta, f, indent=2)

    with open(raw_dir / "string_partners_raw.json", "w", encoding="utf-8") as f:
        json.dump(raw_partners, f, indent=2)
    with open(raw_dir / "string_network_raw.json", "w", encoding="utf-8") as f:
        json.dump(raw_network, f, indent=2)
    with open(raw_dir / "uniprot_raw.json", "w", encoding="utf-8") as f:
        json.dump(raw_uniprot, f, indent=2)

    return {
        "metadata": payload_meta,
        "partners_df": partners_df,
        "families": families,
        "network_df": network_df,
    }


def load_cached_rac1_dataset(cache_dir: str | Path = "data/cache") -> dict:
    #Load cached RAC1 data from disk without making network requests.
    cache_path = Path(cache_dir)
    with open(cache_path / "metadata.json", "r", encoding="utf-8") as f:
        metadata = json.load(f)
    with open(cache_path / "rac1_families.json", "r", encoding="utf-8") as f:
        families = json.load(f)

    partners_path = cache_path / "rac1_raw_partners.csv"
    network_path = cache_path / "rac1_21_network.csv"
    partners_df = pd.read_csv(partners_path) if partners_path.exists() else pd.DataFrame()
    network_df = pd.read_csv(network_path) if network_path.exists() else pd.DataFrame()

    return {
        "metadata": metadata,
        "partners_df": partners_df,
        "families": families,
        "network_df": network_df,
    }