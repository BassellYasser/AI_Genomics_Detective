"""Parsing layer: ESummary JSON -> normalized record. Missing values stay None / []."""
from dataclasses import dataclass, field

SOURCE_DATABASE = "ClinVar (NCBI)"
VARIATION_URL = "https://www.ncbi.nlm.nih.gov/clinvar/variation/{vid}/"


class ParseError(ValueError):
    pass


@dataclass
class VariantRecord:
    variant_id: str
    title: str | None = None
    accession: str | None = None
    variant_type: str | None = None
    gene_symbols: list = field(default_factory=list)
    clinical_significance: str | None = None
    review_status: str | None = None
    last_evaluated: str | None = None
    conditions: list = field(default_factory=list)
    protein_change: str | None = None
    molecular_consequences: list = field(default_factory=list)
    accessions: list = field(default_factory=list)  # RCV / SCV
    source_database: str = SOURCE_DATABASE
    source_url: str | None = None
    retrieved_at: str = ""
    raw_record: dict = field(default_factory=dict)


def _clean(value):
    if value is None:
        return None
    value = str(value).strip()
    return value or None


def parse_summary(raw: dict, variation_id: str, retrieved_at: str) -> VariantRecord:
    """Parse an ESummary response. Raises ParseError if the shape is unexpected,
    and KeyError-free: absent fields simply stay empty."""
    if not isinstance(raw, dict) or "result" not in raw:
        raise ParseError("شكل الرد غير متوقع (مفيش حقل result).")
    result = raw["result"]
    uids = result.get("uids") or []
    doc = result.get(variation_id)
    if doc is None and uids:
        doc = result.get(str(uids[0]))
    if not isinstance(doc, dict):
        raise ParseError("مفيش سجل في الرد لهذا الرقم.")
    if "error" in doc:
        raise ParseError(f"NCBI error: {doc['error']}")

    # Newer responses use germline_classification; older ones clinical_significance.
    cls = doc.get("germline_classification") or doc.get("clinical_significance") or {}
    if not isinstance(cls, dict):
        cls = {}

    conditions = []
    for trait in cls.get("trait_set") or []:
        name = _clean(trait.get("trait_name")) if isinstance(trait, dict) else None
        if name and name not in conditions:
            conditions.append(name)

    genes = []
    for g in doc.get("genes") or []:
        sym = _clean(g.get("symbol")) if isinstance(g, dict) else None
        if sym and sym not in genes:
            genes.append(sym)

    variant_type = None
    for vs in doc.get("variation_set") or []:
        if isinstance(vs, dict) and vs.get("variant_type"):
            variant_type = _clean(vs["variant_type"])
            break

    subs = doc.get("supporting_submissions") or {}
    accessions = []
    for key in ("rcv", "scv"):
        for acc in subs.get(key) or []:
            if acc and acc not in accessions:
                accessions.append(str(acc))

    consequences = [str(c) for c in (doc.get("molecular_consequence_list") or []) if c]

    return VariantRecord(
        variant_id=str(variation_id),
        title=_clean(doc.get("title")),
        accession=_clean(doc.get("accession")),
        variant_type=variant_type,
        gene_symbols=genes,
        clinical_significance=_clean(cls.get("description")),
        review_status=_clean(cls.get("review_status")),
        last_evaluated=_clean(cls.get("last_evaluated")),
        conditions=conditions,
        protein_change=_clean(doc.get("protein_change")),
        molecular_consequences=consequences,
        accessions=accessions,
        source_url=VARIATION_URL.format(vid=variation_id),
        retrieved_at=retrieved_at,
        raw_record=doc,
    )
