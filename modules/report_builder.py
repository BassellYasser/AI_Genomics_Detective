"""Reporting layer: turns a VariantRecord into display-ready sections and data-quality notes."""
import json
from dataclasses import asdict

NOT_PROVIDED = "غير متوفر (not provided)"


def _or_na(value):
    return value if value else NOT_PROVIDED


def data_quality_notes(rec) -> list:
    notes = []
    if not rec.gene_symbols:
        notes.append("لم يرجع رمز الجين (gene symbol) في الرد.")
    if not rec.clinical_significance:
        notes.append("لم يرجع التصنيف السريري. غياب التصنيف لا يعني أن المتغير حميد.")
    if not rec.review_status:
        notes.append("لم يرجع review status.")
    if not rec.conditions:
        notes.append("لم ترجع الحالات/الأمراض المرتبطة.")
    sig = (rec.clinical_significance or "").lower()
    if "conflict" in sig:
        notes.append("ClinVar يشير إلى تفسيرات متعارضة بين المُرسِلين؛ راجع السجل الأصلي للتفاصيل.")
    if "uncertain" in sig:
        notes.append("التصنيف 'Uncertain significance' يعني أن الأدلة غير كافية؛ ليس حكمًا بالحميد أو الممرض.")
    notes.append("لم يقم هذا النموذج الأولي بأي تنبؤ بالتعلم الآلي (not assessed by this prototype).")
    return notes


def build_report(rec) -> dict:
    return {
        "identity": {
            "ClinVar Variation ID": rec.variant_id,
            "Accession": _or_na(rec.accession),
            "Variant name": _or_na(rec.title),
            "Variant type": _or_na(rec.variant_type),
        },
        "gene": {
            "Gene symbol(s)": ", ".join(rec.gene_symbols) or NOT_PROVIDED,
            "Protein change": _or_na(rec.protein_change),
            "Molecular consequence": ", ".join(rec.molecular_consequences) or NOT_PROVIDED,
        },
        "clinical": {
            "ClinVar-reported clinical significance": _or_na(rec.clinical_significance),
            "Review status": _or_na(rec.review_status),
            "Last evaluated": _or_na(rec.last_evaluated),
            "Condition(s)": rec.conditions or [NOT_PROVIDED],
        },
        "evidence": {"Related accessions (RCV/SCV)": rec.accessions[:50],
                     "Total accessions": len(rec.accessions)},
        "provenance": {
            "Source database": rec.source_database,
            "Source URL": rec.source_url,
            "Retrieved at (UTC)": rec.retrieved_at,
        },
        "limitations": data_quality_notes(rec),
    }


def export_json(rec) -> str:
    return json.dumps(asdict(rec), ensure_ascii=False, indent=2, default=str)
