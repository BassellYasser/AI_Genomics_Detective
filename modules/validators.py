"""Input validation for ClinVar Variation IDs."""
import re

MAX_DIGITS = 12


class ValidationError(ValueError):
    """Raised when user input is not an acceptable ClinVar Variation ID."""


def normalize_variation_id(raw) -> str:
    """Return a clean numeric Variation ID string or raise ValidationError.

    Accepts '17662', ' 17662 ', 'VariationID: 17662' is NOT accepted on purpose:
    v0.1 supports one well-defined input type only.
    """
    if raw is None or not str(raw).strip():
        raise ValidationError("من فضلك أدخل ClinVar Variation ID.")
    value = str(raw).strip()
    if not re.fullmatch(r"\d+", value):
        raise ValidationError(
            "الصيغة غير صحيحة: الـ Variation ID لازم يكون أرقام فقط (مثال: 17662)."
        )
    value = value.lstrip("0")
    if not value:
        raise ValidationError("الـ Variation ID لازم يكون رقم أكبر من صفر.")
    if len(value) > MAX_DIGITS:
        raise ValidationError("الرقم طويل جدًا ليكون Variation ID صالح.")
    return value
