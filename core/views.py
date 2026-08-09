import csv
import json
import concurrent.futures
from django.shortcuts import render, redirect
from django.http import JsonResponse, HttpResponse
from django.views.decorators.http import require_GET, require_POST
from django.views.decorators.csrf import csrf_exempt

from .api_clients import (
    fetch_ensembl_gene, fetch_clinvar_variants, fetch_open_targets_data,
    fetch_ensembl_homologues, fetch_ensembl_variants, fetch_ensembl_regulation,
    fetch_clinvar_all_significance,
)
from .cache import cache_get, cache_set, cache_stats, cache_clear_all
from .gnomad_db import fetch_gnomad_variants, fetch_gene_metadata, fetch_drug_mappings

EXAMPLE_GENES = ["BRCA1", "TP53", "EGFR", "PTEN"]
MAX_HISTORY   = 10
CACHE_TTL     = 60 * 60 * 6  # 6 hours


# ─────────────────────────────────────────────────────────────
# Internal helpers
# ─────────────────────────────────────────────────────────────

def _fetch_all(gene: str) -> tuple:
    """Run Ensembl + ClinVar + OT concurrently, with caching."""
    cache_key = f"full:{gene}"
    cached = cache_get(cache_key)
    if cached:
        return cached["ensembl"], cached["clinvar"], cached["ot"]

    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        fe = ex.submit(fetch_ensembl_gene, gene)
        fc = ex.submit(fetch_clinvar_variants, gene)
        fo = ex.submit(fetch_open_targets_data, gene)
        ensembl_data, clinvar_data, ot_data = fe.result(), fc.result(), fo.result()

    cache_set(cache_key, {"ensembl": ensembl_data, "clinvar": clinvar_data, "ot": ot_data}, CACHE_TTL)
    return ensembl_data, clinvar_data, ot_data


def _fetch_extended(gene: str, ensg_id: str) -> tuple:
    """Fetch homologues + Ensembl variation + regulation + ClinVar breakdown, all cached."""
    cache_key = f"ext:{gene}"
    cached = cache_get(cache_key)
    if cached:
        return cached["homologues"], cached["ensembl_variants"], cached["regulation"], cached["clinsig_breakdown"]

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        fh  = ex.submit(fetch_ensembl_homologues, ensg_id)
        fev = ex.submit(fetch_ensembl_variants, ensg_id)
        freg = ex.submit(fetch_ensembl_regulation, ensg_id)
        fcb  = ex.submit(fetch_clinvar_all_significance, gene)
        hom, ev, reg, cb = fh.result(), fev.result(), freg.result(), fcb.result()

    cache_set(cache_key, {"homologues": hom, "ensembl_variants": ev, "regulation": reg, "clinsig_breakdown": cb}, CACHE_TTL)
    return hom, ev, reg, cb


def _record_history(request, gene, ensembl_data, clinvar_data, ot_data):
    history = request.session.get("search_history", [])
    history = [h for h in history if h["gene"] != gene]
    history.insert(0, {
        "gene": gene,
        "ensg_id": ensembl_data.get("id", ""),
        "description": (ensembl_data.get("description") or "")[:80],
        "clinvar_total": clinvar_data.get("total", 0),
        "drug_count": ot_data.get("drug_count", 0),
        "association_count": ot_data.get("association_count", 0),
    })
    request.session["search_history"] = history[:MAX_HISTORY]
    request.session.modified = True


def _get_watchlist(request) -> list:
    return request.session.get("watchlist", [])


def _set_watchlist(request, wl: list):
    request.session["watchlist"] = wl
    request.session.modified = True


# ─────────────────────────────────────────────────────────────
# Page views
# ─────────────────────────────────────────────────────────────

def index(request):
    history   = request.session.get("search_history", [])
    watchlist = _get_watchlist(request)
    return render(request, "gene_search/index.html", {
        "examples":  EXAMPLE_GENES,
        "history":   history,
        "watchlist": watchlist,
    })


def loading(request):
    gene = request.GET.get("gene", "").strip().upper()
    if not gene:
        return redirect("/")
    return render(request, "gene_search/loading.html", {"gene": gene})


def search(request):
    gene = request.GET.get("gene", "").strip().upper()
    if not gene:
        return render(request, "gene_search/index.html", {
            "error":     "Please enter a gene symbol.",
            "examples":  EXAMPLE_GENES,
            "history":   request.session.get("search_history", []),
            "watchlist": _get_watchlist(request),
        })

    ensembl_data, clinvar_data, ot_data = _fetch_all(gene)
    _record_history(request, gene, ensembl_data, clinvar_data, ot_data)

    # Fetch extended data if Ensembl lookup succeeded
    homologues = ensembl_variants = regulation = clinsig_breakdown = None
    if ensembl_data.get("success") and ensembl_data.get("id"):
        ensg_id = ensembl_data["id"]
        homologues, ensembl_variants, regulation, clinsig_breakdown = _fetch_extended(gene, ensg_id)

    # Query local SQLite database (gnomAD variants + gene metadata + drug mappings)
    gnomad_data    = fetch_gnomad_variants(gene, limit=50)
    gene_meta      = fetch_gene_metadata(gene)
    local_drugs    = fetch_drug_mappings(gene)

    watchlist = _get_watchlist(request)
    in_watchlist = any(w["gene"] == gene for w in watchlist)

    context = {
        "gene":                   gene,
        "ensembl":                ensembl_data,
        "clinvar":                clinvar_data,
        "open_targets":           ot_data,
        "homologues":             homologues,
        "ensembl_variants":       ensembl_variants,
        "regulation":             regulation,
        "clinsig_breakdown":      clinsig_breakdown,
        "clinvar_variants_json":  json.dumps(clinvar_data.get("variants", [])),
        "clinsig_breakdown_json": json.dumps(clinsig_breakdown.get("counts", {}) if clinsig_breakdown else {}),
        "examples":               EXAMPLE_GENES,
        "history":                request.session.get("search_history", []),
        "watchlist":              watchlist,
        "in_watchlist":           in_watchlist,
        "cached":                 bool(cache_get(f"full:{gene}")),
        "gnomad":                 gnomad_data,
        "gene_meta":              gene_meta,
        "local_drugs":            local_drugs,
    }
    return render(request, "gene_search/results.html", context)


def compare(request):
    gene_a = request.GET.get("gene_a", "").strip().upper()
    gene_b = request.GET.get("gene_b", "").strip().upper()

    if not gene_a or not gene_b:
        return render(request, "gene_search/compare.html", {
            "examples": EXAMPLE_GENES,
            "error":    "Please enter two gene symbols to compare." if (gene_a or gene_b) else None,
            "gene_a":   gene_a,
            "gene_b":   gene_b,
        })

    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        fa_e = ex.submit(fetch_ensembl_gene, gene_a)
        fa_c = ex.submit(fetch_clinvar_variants, gene_a)
        fa_o = ex.submit(fetch_open_targets_data, gene_a)
        fb_e = ex.submit(fetch_ensembl_gene, gene_b)
        fb_c = ex.submit(fetch_clinvar_variants, gene_b)
        fb_o = ex.submit(fetch_open_targets_data, gene_b)
        a = {"ensembl": fa_e.result(), "clinvar": fa_c.result(), "ot": fa_o.result()}
        b = {"ensembl": fb_e.result(), "clinvar": fb_c.result(), "ot": fb_o.result()}

    return render(request, "gene_search/compare.html", {
        "gene_a": gene_a, "gene_b": gene_b,
        "data_a": a, "data_b": b,
        "examples": EXAMPLE_GENES,
    })


def batch(request):
    """
    Batch search page. POST a newline-separated list of gene symbols,
    get a summary table for all of them.
    """
    results = []
    genes_text = ""
    error = None

    if request.method == "POST":
        genes_text = request.POST.get("genes", "").strip()
        raw = [g.strip().upper() for g in genes_text.replace(",", "\n").splitlines() if g.strip()]
        genes = list(dict.fromkeys(raw))[:20]  # deduplicate, cap at 20

        if not genes:
            error = "Please enter at least one gene symbol."
        else:
            def fetch_one(gene):
                e, c, o = _fetch_all(gene)
                return {
                    "gene": gene,
                    "ensg_id": e.get("id", "—"),
                    "biotype": e.get("biotype", "—"),
                    "chr": e.get("seq_region_name", "—"),
                    "clinvar_total": c.get("total", 0),
                    "drug_count": o.get("drug_count", 0),
                    "association_count": o.get("association_count", 0),
                    "ensembl_ok": e.get("success", False),
                    "ot_ok": o.get("success", False),
                }

            with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
                futures = {ex.submit(fetch_one, g): g for g in genes}
                for fut in concurrent.futures.as_completed(futures):
                    results.append(fut.result())

            results.sort(key=lambda r: r["gene"])

    return render(request, "gene_search/batch.html", {
        "results":    results,
        "genes_text": genes_text,
        "examples":   EXAMPLE_GENES,
        "error":      error,
    })


def watchlist_view(request):
    """Display the saved watchlist."""
    wl = _get_watchlist(request)
    return render(request, "gene_search/watchlist.html", {
        "watchlist": wl,
        "examples":  EXAMPLE_GENES,
    })


def about(request):
    return render(request, "gene_search/about.html")


# ─────────────────────────────────────────────────────────────
# Action endpoints (POST)
# ─────────────────────────────────────────────────────────────

def clear_history(request):
    if request.method == "POST":
        request.session["search_history"] = []
        request.session.modified = True
    return redirect("/")


def watchlist_add(request):
    if request.method == "POST":
        gene = request.POST.get("gene", "").strip().upper()
        if gene:
            wl = _get_watchlist(request)
            if not any(w["gene"] == gene for w in wl):
                wl.append({"gene": gene})
                _set_watchlist(request, wl)
    next_url = request.POST.get("next", f"/search/?gene={gene}")
    return redirect(next_url)


def watchlist_remove(request):
    if request.method == "POST":
        gene = request.POST.get("gene", "").strip().upper()
        wl = [w for w in _get_watchlist(request) if w["gene"] != gene]
        _set_watchlist(request, wl)
    return redirect(request.POST.get("next", "/watchlist/"))


def cache_clear_view(request):
    if request.method == "POST":
        n = cache_clear_all()
        return JsonResponse({"cleared": n})
    stats = cache_stats()
    return JsonResponse(stats)


# ─────────────────────────────────────────────────────────────
# API / Export
# ─────────────────────────────────────────────────────────────

@require_GET
def api_search(request):
    gene = request.GET.get("gene", "").strip().upper()
    if not gene:
        return JsonResponse({"error": "gene parameter required"}, status=400)
    ensembl_data, clinvar_data, ot_data = _fetch_all(gene)
    return JsonResponse({"gene": gene, "ensembl": ensembl_data, "clinvar": clinvar_data, "open_targets": ot_data})


@require_GET
def api_batch(request):
    """
    JSON batch endpoint: GET /api/batch/?genes=BRCA1,TP53,EGFR
    Returns summary rows for each gene.
    """
    raw = request.GET.get("genes", "")
    genes = [g.strip().upper() for g in raw.split(",") if g.strip()][:20]
    if not genes:
        return JsonResponse({"error": "genes parameter required (comma-separated)"}, status=400)

    def fetch_one(gene):
        e, c, o = _fetch_all(gene)
        return {
            "gene": gene,
            "ensg_id": e.get("id"),
            "description": (e.get("description") or "")[:100],
            "clinvar_total": c.get("total", 0),
            "drug_count": o.get("drug_count", 0),
            "association_count": o.get("association_count", 0),
        }

    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        results = list(ex.map(fetch_one, genes))

    return JsonResponse({"genes": genes, "results": results})


@require_GET
def export_csv(request):
    gene = request.GET.get("gene", "").strip().upper()
    if not gene:
        return HttpResponse("gene parameter required", status=400, content_type="text/plain")

    clinvar_data = fetch_clinvar_variants(gene, max_results=50)
    variants = clinvar_data.get("variants", [])
    response = HttpResponse(content_type="text/csv")
    response["Content-Disposition"] = f'attachment; filename="{gene}_clinvar_variants.csv"'
    writer = csv.writer(response)
    writer.writerow(["UID", "Title", "HGVS", "Clinical Significance", "Variation Type",
                     "Review Status", "Last Evaluated", "Genes", "ClinVar URL"])
    for v in variants:
        writer.writerow([v.get("uid"), v.get("title"), v.get("hgvs", ""),
                         v.get("clinical_significance"), v.get("variation_type"),
                         v.get("review_status"), v.get("last_evaluated"),
                         "; ".join(v.get("genes", [])), v.get("clinvar_url")])
    return response


@require_GET
def export_json(request):
    gene = request.GET.get("gene", "").strip().upper()
    if not gene:
        return JsonResponse({"error": "gene parameter required"}, status=400)
    ensembl_data, clinvar_data, ot_data = _fetch_all(gene)
    response = JsonResponse({"gene": gene, "ensembl": ensembl_data, "clinvar": clinvar_data, "open_targets": ot_data}, indent=2)
    response["Content-Disposition"] = f'attachment; filename="{gene}_genomicsdb.json"'
    return response


@require_GET
def export_batch_csv(request):
    """
    Export a batch of genes as one CSV summary.
    GET /export/batch-csv/?genes=BRCA1,TP53,EGFR
    """
    raw = request.GET.get("genes", "")
    genes = [g.strip().upper() for g in raw.split(",") if g.strip()][:20]
    if not genes:
        return HttpResponse("genes parameter required", status=400, content_type="text/plain")

    def fetch_one(gene):
        e, c, o = _fetch_all(gene)
        return {
            "gene": gene,
            "ensg_id": e.get("id", ""),
            "description": (e.get("description") or "")[:120],
            "biotype": e.get("biotype", ""),
            "chr": e.get("seq_region_name", ""),
            "start": e.get("start", ""),
            "end": e.get("end", ""),
            "clinvar_total": c.get("total", 0),
            "drug_count": o.get("drug_count", 0),
            "association_count": o.get("association_count", 0),
        }

    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        rows = list(ex.map(fetch_one, genes))

    response = HttpResponse(content_type="text/csv")
    response["Content-Disposition"] = 'attachment; filename="genomicsdb_batch.csv"'
    writer = csv.writer(response)
    writer.writerow(["Gene", "ENSG ID", "Description", "Biotype", "Chr", "Start", "End",
                     "ClinVar Variants", "Known Drugs", "Disease Associations"])
    for r in rows:
        writer.writerow([r["gene"], r["ensg_id"], r["description"], r["biotype"],
                         r["chr"], r["start"], r["end"],
                         r["clinvar_total"], r["drug_count"], r["association_count"]])
    return response


def favicon(request):
    """Serve a minimal inline SVG favicon to suppress 404 log noise."""
    svg = (
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 32 32">'
        '<rect width="32" height="32" rx="6" fill="#0d1520"/>'
        '<text x="50%" y="50%" dominant-baseline="central" text-anchor="middle" '
        'font-size="20" font-family="monospace" fill="#00d4ff">G</text>'
        '</svg>'
    )
    return HttpResponse(svg, content_type="image/svg+xml")
