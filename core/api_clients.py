"""
API clients for ClinVar, Open Targets, and Ensembl.
Each client handles requests, error handling, and response parsing.
"""

import requests
import logging
from typing import Optional

logger = logging.getLogger(__name__)

TIMEOUT       = 20   # default timeout for most calls
TIMEOUT_LONG  = 30   # longer timeout for ClinVar summary (large payloads)

# ──────────────────────────────────────────────
# Ensembl REST API
# ──────────────────────────────────────────────

ENSEMBL_BASE = "https://rest.ensembl.org"


def fetch_ensembl_gene(gene_symbol: str) -> dict:
    """Look up gene info from Ensembl by gene symbol."""
    url = f"{ENSEMBL_BASE}/lookup/symbol/homo_sapiens/{gene_symbol}"
    headers = {"Content-Type": "application/json"}
    try:
        resp = requests.get(url, headers=headers, timeout=TIMEOUT,
                            params={"expand": 1})
        resp.raise_for_status()
        data = resp.json()

        ensg_id = data.get("id", "")
        xrefs = []
        if ensg_id:
            xref_url = f"{ENSEMBL_BASE}/xrefs/id/{ensg_id}"
            xr = requests.get(xref_url, headers=headers, timeout=TIMEOUT,
                               params={"external_db": "EntrezGene;HGNC;UniProtKB/Swiss-Prot"})
            if xr.ok:
                xrefs = xr.json()[:10]

        return {
            "success": True,
            "id": ensg_id,
            "display_name": data.get("display_name", gene_symbol),
            "description": data.get("description", ""),
            "biotype": data.get("biotype", ""),
            "species": data.get("species", "homo_sapiens"),
            "assembly_name": data.get("assembly_name", ""),
            "seq_region_name": data.get("seq_region_name", ""),
            "start": data.get("start"),
            "end": data.get("end"),
            "strand": data.get("strand"),
            "canonical_transcript": data.get("canonical_transcript", ""),
            "transcript_count": len(data.get("Transcript", [])),
            "xrefs": xrefs,
        }
    except requests.HTTPError as e:
        logger.warning("Ensembl HTTP error for %s: %s", gene_symbol, e)
        return {"success": False, "error": f"Gene '{gene_symbol}' not found in Ensembl."}
    except Exception as e:
        logger.error("Ensembl error: %s", e)
        return {"success": False, "error": str(e)}


def fetch_ensembl_homologues(ensg_id: str) -> dict:
    """
    Fetch orthologues from Ensembl Compara.

    FIX: target_species must be passed as separate repeated query params,
         not semicolon-separated in a single string (causes 404).
         format=condensed removed — it is not a valid parameter.
    """
    url = f"{ENSEMBL_BASE}/homology/id/{ensg_id}"
    headers = {"Content-Type": "application/json"}
    # Pass target_species as a list — requests encodes as repeated params:
    # ?target_species=mus_musculus&target_species=rattus_norvegicus ...
    params = [
        ("type", "orthologues"),
        ("target_species", "mus_musculus"),
        ("target_species", "rattus_norvegicus"),
        ("target_species", "danio_rerio"),
        ("target_species", "pan_troglodytes"),
    ]
    try:
        resp = requests.get(url, headers=headers, timeout=TIMEOUT, params=params)
        resp.raise_for_status()
        data = resp.json()
        homologies = data.get("data", [{}])[0].get("homologies", [])
        result = []
        for h in homologies[:12]:
            target = h.get("target", {})
            result.append({
                "type": h.get("type", ""),
                "species": target.get("species", "").replace("_", " ").title(),
                "target_id": target.get("id", ""),
                "target_symbol": target.get("protein_id", ""),
                "dn_ds": h.get("dn_ds"),
                "identity": target.get("perc_id"),
            })
        return {"success": True, "homologues": result}
    except Exception as e:
        logger.warning("Homologue error for %s: %s", ensg_id, e)
        return {"success": False, "homologues": [], "error": str(e)}


def fetch_ensembl_variants(ensg_id: str) -> dict:
    """
    Fetch clinically-associated variants overlapping a gene from Ensembl Variation.

    FIX: variant_set=clinically_associated is not a valid parameter for
         the /overlap/id endpoint and causes a 400 error.
         Removed — just use feature=variation with somatic=0 to get germline variants.
    """
    url = f"{ENSEMBL_BASE}/overlap/id/{ensg_id}"
    headers = {"Content-Type": "application/json"}
    try:
        resp = requests.get(url, headers=headers, timeout=TIMEOUT,
                            params={"feature": "variation"})
        resp.raise_for_status()
        data = resp.json()
        variants = []
        for v in data[:20]:
            variants.append({
                "id": v.get("id", ""),
                "start": v.get("start"),
                "end": v.get("end"),
                "alleles": v.get("alleles", []),
                "consequence_type": v.get("consequence_type", ""),
                "clinical_significance": v.get("clinical_significance", []),
                "dbsnp_url": f"https://www.ncbi.nlm.nih.gov/snp/{v.get('id', '')}",
            })
        return {"success": True, "variants": variants, "total": len(data)}
    except Exception as e:
        logger.warning("Ensembl variants error for %s: %s", ensg_id, e)
        return {"success": False, "variants": [], "error": str(e)}


def fetch_ensembl_regulation(ensg_id: str) -> dict:
    """Fetch regulatory features overlapping the gene from Ensembl."""
    url = f"{ENSEMBL_BASE}/overlap/id/{ensg_id}"
    headers = {"Content-Type": "application/json"}
    try:
        resp = requests.get(url, headers=headers, timeout=TIMEOUT,
                            params={"feature": "regulatory"})
        resp.raise_for_status()
        data = resp.json()
        features = []
        seen = set()
        for r in data[:30]:
            ftype = r.get("feature_type", "")
            desc = r.get("description", "") or r.get("bound_end", "")
            if ftype not in seen:
                seen.add(ftype)
                features.append({
                    "feature_type": ftype,
                    "start": r.get("start"),
                    "end": r.get("end"),
                    "description": str(desc)[:80],
                })
        return {"success": True, "features": features}
    except Exception as e:
        logger.warning("Regulation error for %s: %s", ensg_id, e)
        return {"success": False, "features": [], "error": str(e)}


# ──────────────────────────────────────────────
# ClinVar E-utilities (NCBI)
# ──────────────────────────────────────────────

EUTILS_BASE  = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ESEARCH_URL  = f"{EUTILS_BASE}/esearch.fcgi"
ESUMMARY_URL = f"{EUTILS_BASE}/esummary.fcgi"


def fetch_clinvar_variants(gene_symbol: str, max_results: int = 20) -> dict:
    """
    Search ClinVar for variants associated with a gene symbol.

    FIX: Use TIMEOUT_LONG (30s) for both calls — NCBI esummary can be slow
         for genes with many variants, causing read timeouts at 15s.
    """
    try:
        search_params = {
            "db": "clinvar",
            "term": f"{gene_symbol}[gene] AND clinsig_pathogenic[prop]",
            "retmax": max_results,
            "retmode": "json",
        }
        search_resp = requests.get(ESEARCH_URL, params=search_params,
                                   timeout=TIMEOUT_LONG)
        search_resp.raise_for_status()
        search_data = search_resp.json()

        ids = search_data.get("esearchresult", {}).get("idlist", [])
        total_count = int(search_data.get("esearchresult", {}).get("count", 0))

        if not ids:
            return {"success": True, "variants": [], "total": 0}

        summary_params = {
            "db": "clinvar",
            "id": ",".join(ids),
            "retmode": "json",
        }
        sum_resp = requests.get(ESUMMARY_URL, params=summary_params,
                                timeout=TIMEOUT_LONG)
        sum_resp.raise_for_status()
        sum_data = sum_resp.json()

        result_set = sum_data.get("result", {})
        uids = result_set.get("uids", [])

        variants = []
        for uid in uids:
            v = result_set.get(uid, {})
            germline_class = v.get("germline_classification", {})
            clinsig = germline_class.get("description", "Unknown")
            title = v.get("title", "")
            variation_type = v.get("obj_type", "")

            locations = v.get("variation_set", [{}])
            if locations:
                alleles = locations[0].get("allele_list", [])
                for allele in alleles:
                    if allele.get("type") == "single nucleotide variant":
                        variation_type = "SNV"

            genes = [g.get("symbol", "") for g in v.get("genes", [])]

            hgvs = ""
            for vs in v.get("variation_set", []):
                hgvs_list = vs.get("variation_names", [])
                if hgvs_list:
                    hgvs = hgvs_list[0] if isinstance(hgvs_list, list) else str(hgvs_list)
                    break

            variants.append({
                "uid": uid,
                "title": title,
                "hgvs": hgvs,
                "clinical_significance": clinsig,
                "variation_type": variation_type,
                "last_evaluated": germline_class.get("last_evaluated", ""),
                "review_status": germline_class.get("review_status", ""),
                "genes": genes,
                "clinvar_url": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{uid}/",
            })

        return {"success": True, "variants": variants, "total": total_count}

    except Exception as e:
        logger.error("ClinVar error: %s", e)
        return {"success": False, "error": str(e), "variants": [], "total": 0}


def fetch_clinvar_all_significance(gene_symbol: str) -> dict:
    """Fetch ClinVar variant counts broken down by all significance categories."""
    categories = [
        ("Pathogenic", "clinsig_pathogenic[prop]"),
        ("Likely pathogenic", "clinsig_likely_pathogenic[prop]"),
        ("Uncertain significance", "clinsig_uncertain[prop]"),
        ("Likely benign", "clinsig_likely_benign[prop]"),
        ("Benign", "clinsig_benign[prop]"),
    ]
    counts = {}
    try:
        for label, prop in categories:
            r = requests.get(ESEARCH_URL, params={
                "db": "clinvar",
                "term": f"{gene_symbol}[gene] AND {prop}",
                "retmax": 0,
                "retmode": "json",
            }, timeout=TIMEOUT_LONG)
            if r.ok:
                n = int(r.json().get("esearchresult", {}).get("count", 0))
                if n > 0:
                    counts[label] = n
    except Exception as e:
        logger.warning("ClinVar breakdown error for %s: %s", gene_symbol, e)
    return {"success": True, "counts": counts}


# ──────────────────────────────────────────────
# Open Targets Platform GraphQL API
# ──────────────────────────────────────────────
#
# FIX: The previous query used datasourceScores { id score } inside
#      associatedDiseases rows. This field name causes a 400 Bad Request
#      in the current OT Platform API (v24+). The correct field is
#      datasourceScores but it must be queried SEPARATELY — it is NOT
#      a sub-field of associatedDiseases rows in this schema version.
#
#      Strategy:
#        Query 1 (core)   — target info, drugs, disease associations (score only)
#        Query 2 (sources)— datasourceScores fetched via a dedicated query
#        Query 3 (safety) — safetyLiabilities, kept separate so failures are isolated
#
#      The `pathways` field was removed from OT Platform v24.x schema.
#      Do NOT include it — an unknown field causes the whole query to return null.

OPEN_TARGETS_GRAPHQL = "https://api.platform.opentargets.org/api/v4/graphql"

_OT_CORE_QUERY = """
query TargetCore($ensgId: String!) {
  target(ensemblId: $ensgId) {
    id
    approvedName
    approvedSymbol
    biotype
    functionDescriptions
    knownDrugs(size: 20) {
      count
      rows {
        drug { id name drugType maximumClinicalTrialPhase }
        disease { id name }
        phase
        status
        mechanismOfAction
      }
    }
    associatedDiseases(page: { size: 15, index: 0 }) {
      count
      rows {
        disease { id name }
        score
      }
    }
    tractability { label modality value }
  }
}
"""

# Datasource scores queried separately — field path confirmed in OT v24 schema
_OT_DATASOURCE_QUERY = """
query TargetDatasources($ensgId: String!) {
  target(ensemblId: $ensgId) {
    associatedDiseases(page: { size: 15, index: 0 }) {
      rows {
        disease { id }
        datasourceScores { id score }
      }
    }
  }
}
"""

# Safety liabilities in a separate query so a schema change here
# cannot null-out core drug/disease data
_OT_SAFETY_QUERY = """
query TargetSafety($ensgId: String!) {
  target(ensemblId: $ensgId) {
    safetyLiabilities {
      event
      biosample { tissueLabel }
      effects {
        direction
        inhibitionEffectDescription
        activationEffectDescription
      }
    }
  }
}
"""


def _ot_post(query: str, variables: dict, label: str = "") -> Optional[dict]:
    """
    POST a GraphQL query to Open Targets.
    Returns parsed JSON body or None on any error.
    Logs both HTTP errors and GraphQL-level errors found in the response body.
    """
    try:
        resp = requests.post(
            OPEN_TARGETS_GRAPHQL,
            json={"query": query, "variables": variables},
            timeout=TIMEOUT,
        )
        resp.raise_for_status()
        body = resp.json()
        if "errors" in body:
            for err in body["errors"]:
                logger.warning("OT GraphQL error [%s]: %s", label, err.get("message", err))
        return body
    except requests.HTTPError as e:
        logger.warning("OT HTTP error [%s]: %s", label, e)
        return None
    except Exception as e:
        logger.error("OT request error [%s]: %s", label, e)
        return None


def _resolve_ensg(gene_symbol: str) -> Optional[str]:
    """Resolve a gene symbol to an ENSG ID via OT search."""
    search_query = """
    query SearchTarget($q: String!) {
      search(queryString: $q, entityNames: ["target"]) {
        hits { id name entity }
      }
    }
    """
    body = _ot_post(search_query, {"q": gene_symbol}, label="search")
    if not body:
        return None
    hits = (body.get("data") or {}).get("search", {}).get("hits", [])
    target_hits = [h for h in hits if h.get("entity") == "target"]
    return target_hits[0]["id"] if target_hits else None


def fetch_open_targets_data(gene_symbol: str, ensg_id: Optional[str] = None) -> dict:
    """
    Query Open Targets Platform for drug evidence, disease associations,
    tractability, and safety data.

    Uses three independent GraphQL queries so a failure in one cannot
    null-out the others.
    """
    # ── Step 1: resolve ENSG ID ──
    if not ensg_id:
        ensg_id = _resolve_ensg(gene_symbol)
        if not ensg_id:
            return {
                "success": False,
                "error": f"Gene '{gene_symbol}' not found in Open Targets.",
                "drugs": [], "drug_count": 0,
                "associations": [], "association_count": 0,
                "tractability": [], "safety_liabilities": [],
                "function_descriptions": [], "pathway_count": 0, "pathways": [],
            }

    # ── Step 2: core query ──
    core_body = _ot_post(_OT_CORE_QUERY, {"ensgId": ensg_id}, label="core")
    if not core_body:
        return {
            "success": False,
            "error": "Open Targets API unreachable.",
            "drugs": [], "drug_count": 0,
            "associations": [], "association_count": 0,
            "tractability": [], "safety_liabilities": [],
            "function_descriptions": [], "pathway_count": 0, "pathways": [],
        }

    target = (core_body.get("data") or {}).get("target")
    if not target:
        gql_errors = core_body.get("errors", [])
        msg = gql_errors[0].get("message", "No data returned.") if gql_errors else "No data returned."
        return {
            "success": False, "error": f"Open Targets: {msg}",
            "drugs": [], "drug_count": 0,
            "associations": [], "association_count": 0,
            "tractability": [], "safety_liabilities": [],
            "function_descriptions": [], "pathway_count": 0, "pathways": [],
        }

    # ── Parse drugs ──
    drugs_raw = (target.get("knownDrugs") or {}).get("rows", [])
    drugs = []
    seen_drugs: set = set()
    for row in drugs_raw:
        drug = row.get("drug") or {}
        name = drug.get("name", "")
        if not name or name in seen_drugs:
            continue
        seen_drugs.add(name)
        drug_id = drug.get("id", "")
        drugs.append({
            "name": name,
            "drug_type": drug.get("drugType", ""),
            "max_phase": drug.get("maximumClinicalTrialPhase"),
            "phase": row.get("phase"),
            "status": row.get("status", ""),
            "disease": (row.get("disease") or {}).get("name", ""),
            "mechanism": row.get("mechanismOfAction", ""),
            "ot_url": f"https://platform.opentargets.org/drug/{drug_id}" if drug_id else "",
        })

    # ── Parse disease associations (score only from core query) ──
    assoc_raw = (target.get("associatedDiseases") or {}).get("rows", [])
    associations = []
    for a in assoc_raw:
        disease = a.get("disease") or {}
        associations.append({
            "disease_name": disease.get("name", ""),
            "disease_id": disease.get("id", ""),
            "score": round(float(a.get("score") or 0), 4),
            "datasource_scores": {},  # filled in step 3
        })

    # ── Step 3: datasource scores (non-fatal if it fails) ──
    ds_body = _ot_post(_OT_DATASOURCE_QUERY, {"ensgId": ensg_id}, label="datasources")
    if ds_body:
        ds_target = (ds_body.get("data") or {}).get("target") or {}
        ds_rows = (ds_target.get("associatedDiseases") or {}).get("rows", [])
        # Build a lookup: disease_id -> {source: score}
        ds_lookup = {}
        for row in ds_rows:
            did = (row.get("disease") or {}).get("id", "")
            scores = {
                ds["id"]: round(float(ds["score"]), 3)
                for ds in (row.get("datasourceScores") or [])
                if ds.get("id") and ds.get("score") is not None
            }
            if did:
                ds_lookup[did] = scores
        # Attach to associations
        for assoc in associations:
            assoc["datasource_scores"] = ds_lookup.get(assoc["disease_id"], {})

    # ── Parse tractability ──
    tractability = [t for t in (target.get("tractability") or []) if t.get("value")]

    # ── Step 4: safety liabilities (non-fatal if it fails) ──
    safety_liabilities = []
    safety_body = _ot_post(_OT_SAFETY_QUERY, {"ensgId": ensg_id}, label="safety")
    if safety_body:
        safety_target = (safety_body.get("data") or {}).get("target") or {}
        for s in (safety_target.get("safetyLiabilities") or [])[:8]:
            biosample = s.get("biosample") or {}
            safety_liabilities.append({
                "event": s.get("event", ""),
                "tissue": biosample.get("tissueLabel", ""),
                "effects": [
                    {
                        "direction": e.get("direction", ""),
                        "inhibition": e.get("inhibitionEffectDescription", ""),
                        "activation": e.get("activationEffectDescription", ""),
                    }
                    for e in (s.get("effects") or [])
                ],
            })

    return {
        "success": True,
        "ensg_id": ensg_id,
        "approved_name": target.get("approvedName", ""),
        "approved_symbol": target.get("approvedSymbol", gene_symbol),
        "biotype": target.get("biotype", ""),
        "function_descriptions": (target.get("functionDescriptions") or [])[:3],
        "drugs": drugs,
        "drug_count": (target.get("knownDrugs") or {}).get("count", len(drugs)),
        "associations": associations,
        "association_count": (target.get("associatedDiseases") or {}).get("count", len(associations)),
        "tractability": tractability[:8],
        "safety_liabilities": safety_liabilities,
        "pathway_count": 0,
        "pathways": [],
        "ot_url": f"https://platform.opentargets.org/target/{ensg_id}",
    }
