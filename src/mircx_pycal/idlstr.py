"""IDL string helpers whose exact behaviour the port depends on."""
import re


def strcompress(s):
    """IDL STRCOMPRESS: collapse each whitespace run to one space (no trimming)."""
    return re.sub(r"\s+", " ", s)


def string_vector(st, delim=" "):
    """Libraries/JDM_Misc/string_vector.pro lines 10-43 (no /cleanup).

    Trims and compresses whitespace first, then splits on `delim`, keeping
    empty fields (a trailing delimiter gives a trailing '').
    """
    return strcompress(st.strip()).split(delim)
