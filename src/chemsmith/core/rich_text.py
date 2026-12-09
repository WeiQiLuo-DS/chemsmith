"""Chemical rich-text parser producing multi-span <s> runs with Symbol-font Greek."""

from __future__ import annotations

import re
from typing import Any, Dict, List, Optional, Tuple


_UNICODE_GREEK_TO_SYMBOL = {
    "α": "a",
    "β": "b",
    "γ": "g",
    "δ": "d",
    "ε": "e",
    "ζ": "z",
    "η": "h",
    "θ": "q",
    "κ": "k",
    "λ": "l",
    "μ": "m",
    "ν": "n",
    "ξ": "x",
    "π": "p",
    "ρ": "r",
    "σ": "s",
    "τ": "t",
    "φ": "f",
    "χ": "c",
    "ψ": "y",
    "ω": "w",
    "Α": "A",
    "Β": "B",
    "Γ": "G",
    "Δ": "D",
    "Θ": "Q",
    "Λ": "L",
    "Ξ": "X",
    "Π": "P",
    "Σ": "S",
    "Φ": "F",
    "Ψ": "Y",
    "Ω": "W",
}

_CHEM_DIGIT_SPLIT_RE = re.compile(r"([A-Za-z0-9\)\'\-\+]+)")


def _resolve_color_idx(color_spec: Any, style: Optional[Dict[str, Any]], default: int = 3) -> int:
    if isinstance(color_spec, int):
        return color_spec
    if isinstance(color_spec, str) and style:
        cidx = style.get("color_indices", {}).get(color_spec)
        if cidx is not None:
            return int(cidx)
    return default


def _split_greek(text: str, font_id: int, size: float, face: int, color_idx: int, symbol_font_id: int) -> List[Dict[str, Any]]:
    """Split any Unicode Greek characters into Symbol-font ASCII runs."""
    out: List[Dict[str, Any]] = []
    buf: List[str] = []
    cur_sym: Optional[bool] = None

    def flush():
        if buf:
            out.append({
                "text": "".join(buf),
                "font": symbol_font_id if cur_sym else font_id,
                "size": size,
                "face": face,
                "color_idx": color_idx,
            })
            buf.clear()

    for ch in text:
        mapped = _UNICODE_GREEK_TO_SYMBOL.get(ch)
        is_sym = mapped is not None
        if cur_sym is not None and is_sym != cur_sym:
            flush()
        cur_sym = is_sym
        buf.append(mapped if mapped is not None else ch)
    flush()
    return out


def _auto_chem_subscripts(
    text: str,
    font_id: int,
    size: float,
    face: int,
    color_idx: int,
    symbol_font_id: int,
) -> List[Dict[str, Any]]:
    """Detect stoichiometric formula subscripts (CF3, H2O, Et3N, (EtO)2) without mangling C2/C6/5a/85%."""
    if not text:
        return []
    out: List[Dict[str, Any]] = []
    # Match digit blocks inside chemical words (2+ preceding letters, ) + digits, H/N/O/F + digits before element/end)
    pat = re.compile(
        r"(?:(?<=\))|(?<=[A-Za-z]{2})|(?<=[HNOSF](?=\d))|(?<=C(?=\d[A-Z])))(\d+)(?![A-Za-z]{0,2}[0-9%]|h\b|M\b|eq|equiv|%|Å|°)"
    )
    pos = 0
    for m in pat.finditer(text):
        # Avoid subscripting C1..C9 site markers or compound labels like 5a or 'H2' when part of '5a'
        start, end = m.span(1)
        tail = text[end:]
        head = text[:start]
        if head.endswith(("Entry ", "Fig. ", "Scheme ", "Neu", "GM")) or re.search(r"(?:^|[^A-Za-z])C$", head):
            if head.endswith(("Neu", "GM")) or not (tail and tail[0].isupper()):
                continue
        if tail.startswith((".", " ", "h", "M", "%", "Å", "°")) and len(head) == 1 and head == "C":
            continue
        if re.match(r"^[a-g]\b", tail):
            # e.g. 5a, 5b when preceded by nothing; check head
            if not head or not head[-1].isalpha():
                continue
        if start > pos:
            out.extend(_split_greek(text[pos:start], font_id, size, face, color_idx, symbol_font_id))
        out.append({
            "text": m.group(1),
            "font": font_id,
            "size": size,
            "face": face | 32,
            "color_idx": color_idx,
        })
        pos = end
    if pos < len(text):
        out.extend(_split_greek(text[pos:], font_id, size, face, color_idx, symbol_font_id))
    return out


def _find_matching_brace(s: str, open_idx: int) -> int:
    depth = 0
    for i in range(open_idx, len(s)):
        if s[i] == "{":
            depth += 1
        elif s[i] == "}":
            depth -= 1
            if depth == 0:
                return i
    return -1


def parse_rich_text(
    spec: Any,
    *,
    default_color_idx: int = 3,
    default_size: float = 14.0,
    default_face: int = 0,
    label_font_id: int = 3,
    symbol_font_id: int = 7,
    style: Optional[Dict[str, Any]] = None,
    auto_chem: bool = True,
) -> List[Dict[str, Any]]:
    """Parse markdown/chem inline markup or explicit span dicts into ChemDraw <s> runs.

    Inline markup supported:
      **bold**, *italic*, _{sub}, ^{sup}, %^a / %^b, {sym:a}, {color:name|text}.
    Any Unicode Greek character (alpha, beta, ...) is mapped automatically to Symbol font ASCII.
    """
    if isinstance(spec, list):
        out: List[Dict[str, Any]] = []
        for item in spec:
            if not isinstance(item, dict):
                continue
            txt = str(item.get("text", ""))
            if not txt:
                continue
            font_id = int(item.get("font", label_font_id))
            sz = float(item.get("size", default_size))
            fc = int(item.get("face", default_face))
            cidx = _resolve_color_idx(item.get("color_idx", item.get("color")), style, default_color_idx)
            if font_id == symbol_font_id:
                out.append({"text": txt, "font": symbol_font_id, "size": sz, "face": fc, "color_idx": cidx})
            else:
                out.extend(_split_greek(txt, font_id, sz, fc, cidx, symbol_font_id))
        return out

    raw = str(spec or "")
    if not raw:
        return []

    spans: List[Dict[str, Any]] = []

    def emit_plain(chunk: str, cur_face: int, cur_col: int) -> None:
        if not chunk:
            return
        if auto_chem:
            spans.extend(_auto_chem_subscripts(chunk, label_font_id, default_size, cur_face, cur_col, symbol_font_id))
        else:
            spans.extend(_split_greek(chunk, label_font_id, default_size, cur_face, cur_col, symbol_font_id))

    def walk(s: str, cur_face: int, cur_col: int) -> None:
        i = 0
        plain: List[str] = []
        n = len(s)
        while i < n:
            if s.startswith("**", i):
                end = s.find("**", i + 2)
                if end != -1:
                    emit_plain("".join(plain), cur_face, cur_col)
                    plain.clear()
                    walk(s[i + 2:end], cur_face | 1, cur_col)
                    i = end + 2
                    continue
            if s[i] == "*":
                end = s.find("*", i + 1)
                if end != -1 and end > i + 1:
                    emit_plain("".join(plain), cur_face, cur_col)
                    plain.clear()
                    walk(s[i + 1:end], cur_face | 2, cur_col)
                    i = end + 1
                    continue
            if s.startswith("_{", i):
                end = _find_matching_brace(s, i + 1)
                if end != -1:
                    emit_plain("".join(plain), cur_face, cur_col)
                    plain.clear()
                    walk(s[i + 2:end], cur_face | 32, cur_col)
                    i = end + 1
                    continue
            if s.startswith("^{", i):
                end = _find_matching_brace(s, i + 1)
                if end != -1:
                    emit_plain("".join(plain), cur_face, cur_col)
                    plain.clear()
                    walk(s[i + 2:end], cur_face | 64, cur_col)
                    i = end + 1
                    continue
            if s.startswith("{sym:", i):
                end = _find_matching_brace(s, i)
                if end != -1:
                    emit_plain("".join(plain), cur_face, cur_col)
                    plain.clear()
                    sym_txt = s[i + 5:end]
                    sym_txt = "".join(_UNICODE_GREEK_TO_SYMBOL.get(ch, ch) for ch in sym_txt)
                    spans.append({
                        "text": sym_txt,
                        "font": symbol_font_id,
                        "size": default_size,
                        "face": cur_face,
                        "color_idx": cur_col,
                    })
                    i = end + 1
                    continue
            if s.startswith("{color:", i):
                end = _find_matching_brace(s, i)
                if end != -1:
                    inner = s[i + 7:end]
                    if "|" in inner:
                        cname, body = inner.split("|", 1)
                        emit_plain("".join(plain), cur_face, cur_col)
                        plain.clear()
                        new_col = _resolve_color_idx(cname.strip(), style, cur_col)
                        walk(body, cur_face, new_col)
                        i = end + 1
                        continue
            if s[i] == "^" and i > 0 and s[i - 1] in ("%", ")", "d", "h", "r") and i + 1 < n and s[i + 1].isalpha():
                emit_plain("".join(plain), cur_face, cur_col)
                plain.clear()
                spans.append({
                    "text": s[i + 1],
                    "font": label_font_id,
                    "size": default_size,
                    "face": cur_face | 64,
                    "color_idx": cur_col,
                })
                i += 2
                continue
            plain.append(s[i])
            i += 1
        emit_plain("".join(plain), cur_face, cur_col)

    walk(raw, default_face, default_color_idx)

    # Merge adjacent spans with identical style
    merged: List[Dict[str, Any]] = []
    for sp in spans:
        if (
            merged
            and merged[-1]["font"] == sp["font"]
            and merged[-1]["size"] == sp["size"]
            and merged[-1]["face"] == sp["face"]
            and merged[-1]["color_idx"] == sp["color_idx"]
        ):
            merged[-1]["text"] += sp["text"]
        else:
            merged.append(sp)
    return merged


def estimate_spans_width_height(spans: List[Dict[str, Any]], default_size: float = 14.0) -> Tuple[float, float]:
    """Estimate multi-line bounding width and height (pt) for parsed spans."""
    if not spans:
        return (0.0, 0.0)
    lines_w: List[float] = [0.0]
    max_sz = default_size
    for sp in spans:
        sz = float(sp.get("size", default_size))
        max_sz = max(max_sz, sz)
        fc = int(sp.get("face", 0))
        scale = 0.68 if (fc & 96) else 1.0
        parts = str(sp.get("text", "")).split("\n")
        for idx_p, part in enumerate(parts):
            if idx_p > 0:
                lines_w.append(0.0)
            lines_w[-1] += len(part) * 0.56 * sz * scale
    w = max(max(lines_w), 0.55 * max_sz)
    n_lines = max(1, len(lines_w))
    h = 0.86 * max_sz + (n_lines - 1) * 1.18 * max_sz
    return w, h


def estimate_spans_bbox(
    spans: List[Dict[str, Any]],
    x: float,
    y: float,
    justification: str = "Center",
    default_size: float = 14.0,
) -> Tuple[float, float, float, float]:
    """Estimate (x0, y0, x1, y1) page-space bbox for a rich-text <t> caption anchored at (x, y)."""
    w, h = estimate_spans_width_height(spans, default_size=default_size)
    max_sz = max((float(sp.get("size", default_size)) for sp in spans), default=default_size)
    top = y - 0.72 * max_sz
    bottom = top + h
    j = (justification or "Left").lower()
    if j == "right":
        return (x - w, top, x, bottom)
    if j == "center":
        return (x - 0.5 * w, top, x + 0.5 * w, bottom)
    return (x, top, x + w, bottom)


def flip_prefix_oxygen_label(label: str) -> str:
    """Flip oxygen-first substituent labels for left-side display (OPG->PGO, OR->RO, OR'->R'O)."""
    if not label or len(label) < 2:
        return label
    if label[0] == "O" and not label[1].isdigit() and not label.startswith(("Os", "Og")) and not label.endswith("O"):
        return label[1:] + "O"
    return label


_GENERIC_ATOM_SUB_RE = re.compile(r"(?<=[RXLZMYEDG])(\d+)|(?<=\))([nmxk])(?![a-z])")


def parse_atom_label(
    text: str,
    *,
    default_color_idx: int = 3,
    default_size: float = 14.0,
    label_font_id: int = 3,
    symbol_font_id: int = 7,
    style: Optional[Dict[str, Any]] = None,
) -> List[Dict[str, Any]]:
    """Parse GenericNickname/atom label text with chemical subscripts (CH2R, CF2R, R1, R1O)."""
    spans = parse_rich_text(
        text,
        default_color_idx=default_color_idx,
        default_size=default_size,
        default_face=0,
        label_font_id=label_font_id,
        symbol_font_id=symbol_font_id,
        style=style,
        auto_chem=True,
    )
    out: List[Dict[str, Any]] = []
    for sp in spans:
        fc = int(sp.get("face", 0))
        txt = str(sp.get("text", ""))
        if (fc & 96) or int(sp.get("font", label_font_id)) == symbol_font_id:
            out.append(sp)
            continue
        pos = 0
        for m in _GENERIC_ATOM_SUB_RE.finditer(txt):
            g_idx = 1 if m.group(1) is not None else 2
            st, en = m.span(g_idx)
            if st > pos:
                out.append({**sp, "text": txt[pos:st]})
            out.append({**sp, "text": m.group(g_idx), "face": fc | 32})
            pos = en
        if pos < len(txt):
            out.append({**sp, "text": txt[pos:]})
    return out


def resolve_atom_label_layout(
    node: Dict[str, Any],
    nbr_xs: List[float],
    bond_len: float = 25.2,
    label_size: float = 14.0,
) -> Tuple[str, str, float, float]:
    """Compute (display_text, justification, tx, ty) for an atom/GenericNickname label."""
    shown_lbl = str(node.get("custom_text") or node.get("explicit_label") or "")
    x = float(node["x"])
    y = float(node["y"])
    dx_bond = (x - (sum(nbr_xs) / len(nbr_xs))) if nbr_xs else 0.0
    if dx_bond < -0.5:
        return (
            flip_prefix_oxygen_label(shown_lbl),
            "Right",
            x + 0.36 * label_size,
            y + 0.39 * label_size,
        )
    return (
        shown_lbl,
        "Left",
        x - 0.36 * label_size,
        y + 0.39 * label_size,
    )


SYMBOL_ASCII_TO_UNICODE: Dict[str, str] = {v: k for k, v in _UNICODE_GREEK_TO_SYMBOL.items()}
SYMBOL_ASCII_TO_UNICODE.update({
    "\xb0": "°",
    "\xb1": "±",
    "\xa3": "≤",
    "\xb3": "≥",
    "\xb9": "≠",
    "\xbb": "≈",
    "\xb4": "×",
    "\xd7": "·",
    "\xae": "→",
    "\xac": "←",
    "\xab": "↔",
    "\xba": "≡",
})


def symbol_ascii_to_unicode(text: str) -> str:
    """Convert Symbol-font ASCII glyphs into Unicode for clean-room SVG/PNG display (never for CDXML)."""
    if not text:
        return text
    return "".join(SYMBOL_ASCII_TO_UNICODE.get(ch, ch) for ch in text)
