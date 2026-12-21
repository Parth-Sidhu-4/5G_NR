"""Type-0 RBG layout (TS 38.214 §5.1.2.2.1), as described in report §6.2.
Only the table cell the report cites is implemented (config 1, BWP 37-72 PRBs -> P=4).
Other cells are deliberately NOT filled in from memory."""
from typing import List


def nominal_rbg_size(bwp_size: int, configuration: int = 1) -> int:
    if configuration == 1 and 37 <= bwp_size <= 72:
        return 4
    raise NotImplementedError(
        "Only config 1 / BWP 37-72 PRBs (P=4) is implemented; add other cells only after "
        "reading TS 38.214 Table 5.1.2.2.1-1.")


def build_rbgs(bwp_start: int, bwp_size: int, p: int) -> List[int]:
    """Return PRB counts per RBG (index 0 = lowest). First = P - start mod P,
    last = (start+size) mod P if non-zero else P, middle = P (report §6.2)."""
    n_rbg = -(-(bwp_size + bwp_start % p) // p)  # ceil
    sizes = [p] * n_rbg
    sizes[0] = p - (bwp_start % p)
    if n_rbg > 1:
        rem = (bwp_start + bwp_size) % p
        sizes[-1] = rem if rem else p
    else:
        sizes[0] = bwp_size
    assert sum(sizes) == bwp_size, "RBG sizes must tile the BWP"
    return sizes


def rbg_prb_ranges(sizes: List[int]):
    """Contiguous PRB index ranges per RBG (non-interleaved VRB-to-PRB mapping, report §6.2)."""
    out, k = [], 0
    for s in sizes:
        out.append(list(range(k, k + s)))
        k += s
    return out
