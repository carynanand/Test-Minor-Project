from django import template

register = template.Library()


@register.filter
def percent(value):
    """Convert a 0-1 float score to a CSS percentage string."""
    try:
        return f"{float(value) * 100:.1f}%"
    except (ValueError, TypeError):
        return "0%"


@register.filter
def phase_label(value):
    """Return a human-readable clinical trial phase label."""
    phases = {
        0: "Preclinical",
        1: "Phase I",
        2: "Phase II",
        3: "Phase III",
        4: "Approved",
    }
    try:
        return phases.get(int(value), f"Phase {value}")
    except (ValueError, TypeError):
        return str(value) if value else "—"


@register.filter
def clinsig_class(value):
    """Return a CSS class name based on clinical significance string."""
    if not value:
        return "pill-vus"
    v = value.lower()
    if "likely pathogenic" in v:
        return "pill-likely_pathogenic"
    if "pathogenic" in v:
        return "pill-pathogenic"
    if "likely benign" in v:
        return "pill-likely_benign"
    if "benign" in v:
        return "pill-benign"
    return "pill-vus"


@register.filter
def get_item(dictionary, key):
    """Allow dict[key] access in templates: {{ mydict|get_item:'key' }}"""
    if isinstance(dictionary, dict):
        return dictionary.get(key)
    return None
