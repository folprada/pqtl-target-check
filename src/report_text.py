"""Small helpers for turning values of the result tables into text.

Used by src/make_report.py. Each function has a test in
tests/test_report_text.py.
"""

SUPERSCRIPT = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def power_of_ten_text(value):
    """Write a small number the way a paper does: 1.8e-09 becomes "1.8 × 10⁻⁹".

    The number is first rounded to two digits, as Python's "e" format does.
    """
    mantissa, exponent = f"{value:.1e}".split("e")
    return f"{mantissa} × 10{str(int(exponent)).translate(SUPERSCRIPT)}"


def shorten_allele(allele, longest=6):
    """Shorten a long allele for a table: its first letters and its length.

    Alleles of up to `longest` letters are returned as they are. Example:
    "ACTTTTTTTTTTTTT" (15 letters) becomes "ACTT... (15 letters)".
    """
    if len(allele) <= longest:
        return allele
    return f"{allele[:4]}... ({len(allele)} letters)"


def one_row(rows, column, value, starts_with=False):
    """Return the one row of a table whose `column` equals `value`.

    With starts_with=True the column only has to begin with `value`. It is an
    error if no row or more than one row fits, so that a report never
    silently shows the wrong line of a table.
    """
    if starts_with:
        found = [row for row in rows if row[column].startswith(value)]
    else:
        found = [row for row in rows if row[column] == value]
    if len(found) != 1:
        raise ValueError(f"{len(found)} rows with {column} = '{value}', expected exactly 1")
    return found[0]


def paragraphs_without_comments(text):
    """Split a Markdown text into paragraphs and drop HTML comments.

    The sentence files in results/tables start with a comment line that says
    which script made them. The report needs the sentences only.
    """
    paragraphs = [part.strip() for part in text.split("\n\n")]
    return [part for part in paragraphs if part and not part.startswith("<!--")]
