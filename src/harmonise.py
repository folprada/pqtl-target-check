"""Making effects from different sources count the same allele.

A beta is always "per extra copy of the effect allele". If one source counts
T and another counts G, the same fact has opposite signs. Before two betas are
compared they must be expressed for the same allele.

Each function has a hand-checked test in tests/test_harmonise.py.
"""


def switch_effect_allele(beta, freq):
    """Return (beta, frequency) counted for the other allele of a variant.

    The sign of beta flips and the frequency f becomes 1 - f. Example: if T
    lowers a protein by 0.5 and 2% of allele copies are T, then G raises it
    by 0.5 and 98% of the copies are G.
    """
    return -beta, 1 - freq


def beta_for_allele(beta, effect_allele, other_allele, wanted_allele):
    """Return beta expressed per copy of `wanted_allele`.

    `beta` is given per copy of `effect_allele`, compared with `other_allele`.
      wanted allele is the effect allele  -> beta as it is
      wanted allele is the other allele   -> the sign flips
      wanted allele is neither            -> None (the two sources do not
                                             describe the same pair of alleles)
    Upper and lower case are treated as the same letter.
    """
    wanted = wanted_allele.upper()
    if wanted == effect_allele.upper():
        return beta
    if wanted == other_allele.upper():
        return -beta
    return None


def trim_shared_letters(allele_a, allele_b):
    """Write a pair of alleles in its shortest form and return it as a tuple.

    Sources write the same variant in different ways. deCODE can write a
    one-letter change with a long tail that both alleles share, for example
    TGGAGC / CGGAGC, where others write T / C. Letters that both alleles share
    at the end are removed, then letters they share at the start, but each
    allele always keeps at least one letter:

        TGGAGC / CGGAGC  ->  T / C
        TGGG   / TGGGG   ->  T / TG      (an extra G: a short insertion)

    If the two alleles are equal, or one is the placeholder '!', nothing can
    be trimmed and the pair is returned as it is.
    """
    a, b = allele_a, allele_b
    if a == b or "!" in (a, b):
        return a, b
    while len(a) > 1 and len(b) > 1 and a[-1] == b[-1]:
        a, b = a[:-1], b[:-1]
    while len(a) > 1 and len(b) > 1 and a[0] == b[0]:
        a, b = a[1:], b[1:]
    return a, b
