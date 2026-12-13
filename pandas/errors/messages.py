"""
Shared error message templates, kept in one place so the wording stays consistent.
"""

# for a value setitem-like validation rejects; callers may append a dtype-specific hint
INVALID_SETITEM_VALUE = "Invalid value '{value!s}' for dtype '{dtype}'"
# for list-likes and NA-like scalars, whose text is long or misleading
INVALID_SETITEM_LISTLIKE = "Invalid value for dtype '{dtype}'"

# For a reduction, accumulation, or groupby operation a dtype cannot perform.
# Use as REDUCTION_MESSAGE.format(dtype=..., name=...).
REDUCTION_MESSAGE = "dtype '{dtype}' does not support operation '{name}'"
