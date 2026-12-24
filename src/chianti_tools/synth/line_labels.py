"""Display names for selected emission lines.

Identifiers remain stable in data products, file names, ledgers and receipts.
The wavelength in a named display label is conventional/nominal, not a
replacement for the actual transition wavelength in the scientific metadata.
"""
import re
from types import MappingProxyType

# Explicit catalogue: forbidden brackets are assigned to identified lines, not
# inferred from an ion's Roman numeral. The standard X-ray component names
# are retained rather than manufacturing a wavelength for a multiplet.
_labels = {
    "OIII_5007": "[O III] 5007",
    "OIII_4363": "[O III] 4363",
    "NII_6584": "[N II] 6584",
    "SII_6716": "[S II] 6716",
    "SII_6731": "[S II] 6731",
    "CIV_1548": "C IV 1548",
    "OVI_1032": "O VI 1032",
    "OVII_21p60": "O VII 21.60",
    "OVIII_18p97": "O VIII 18.97",
    "Halpha": "Hα 6563",
    "Hbeta": "Hβ 4861",
    "Hgamma": "Hγ 4340",
    "Lya": "Lyα 1216",
    "HeII1640": "He II 1640",
    "HeII4686": "He II 4686",
}
for _ion, _display in (("SiXIII", "Si XIII"), ("SXV", "S XV"), ("FeXXV", "Fe XXV")):
    for _component in ("w", "x", "y", "z"):
        _labels[f"{_ion}_{_component}"] = f"{_display} {_component}"
for _ion, _display in (("SiXIV", "Si XIV"), ("SXVI", "S XVI"), ("FeXXVI", "Fe XXVI")):
    for _component in (1, 2):
        _labels[f"{_ion}_Lyalpha{_component}"] = f"{_display} Lyα{_component}"
LINE_DISPLAY_LABELS = MappingProxyType(_labels)

# Input aliases are exact, never used as data identifiers or file names.
_aliases = dict(_labels)
for _key, _value in _labels.items():
    _aliases.setdefault(_key.replace("_", ""), _value)
    if _key.startswith("HeII"):
        _aliases["HeII_" + _key[4:]] = _value

# Match complete tokens, including when surrounded by punctuation or
# underscores in a descriptive title. Do not rewrite longer ion identifiers.
_pattern = re.compile(
    r"(?<![A-Za-z0-9])(?:"
    + "|".join(re.escape(k) for k in sorted(_aliases, key=len, reverse=True))
    + r")(?![A-Za-z0-9])"
)


def format_line_label(identifier):
    """Return a conventional display label for a registered line ID.

    Unknown labels and already formatted labels are returned unchanged.
    No change to the scientific wavelength, species, support, or power.
    """
    text = str(identifier)
    return _aliases.get(text, text)


def format_line_text(text):
    """Format registered line IDs embedded in titles, legends, or annotations.

    Scope/coverage qualifiers and all other text are preserved verbatim.
    Use only for display, never to generate data keys or output file names.
    """
    return _pattern.sub(lambda match: _aliases[match.group()], str(text))
