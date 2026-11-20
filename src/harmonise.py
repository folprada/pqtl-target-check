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


def is_same_test_mirrored(beta_a, se_a, n_a, beta_b, se_b, n_b):
    """Do two rows at one position state one test, counted for opposite alleles?

    deCODE's files can hold the same test twice: once per copy of an allele
    (for example A, compared with C) and once per copy of "everything that is
    not A" (written C:C). The two rows then have the same standard error and
    the same number of people, and betas that differ only in their sign.

    A beta of exactly 0 is not accepted, because -0 equals 0: two unrelated
    rows that both show 0 would otherwise look like mirrors.
    """
    return beta_a != 0 and beta_a == -beta_b and se_a == se_b and n_a == n_b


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


# The partner of each DNA letter on the opposite strand of the double helix.
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def is_strand_ambiguous(allele_a, allele_b):
    """Return True for the variants whose strand cannot be told from the letters.

    DNA has two strands, and each letter has a fixed partner on the other one:
    A with T, C with G. A file that reads the other strand writes a G/T variant
    as C/A, which is easy to spot and repair. But an A/T variant read from the
    other strand is written T/A: the same two letters, swapped. The file then
    looks as if it counted the other allele, and the sign of beta would be
    flipped by mistake. The same holds for C/G. For these two pairs the letters
    alone cannot tell which allele is meant.
    """
    a, b = allele_a.upper(), allele_b.upper()
    return COMPLEMENT.get(a) == b


def harmonise_to_allele(beta, freq, effect_allele, other_allele, wanted_allele):
    """Express an effect and its allele frequency per copy of `wanted_allele`.

    Returns a dictionary with "beta", "freq" and "flipped" (True if the file
    counted the other allele, so that sign and frequency were switched).
    Returns None if the wanted allele is not one of the two alleles.
    """
    effect, other = trim_shared_letters(effect_allele.upper(), other_allele.upper())
    wanted = wanted_allele.upper()
    if wanted == effect:
        return {"beta": beta, "freq": freq, "flipped": False}
    if wanted == other:
        new_beta, new_freq = switch_effect_allele(beta, freq)
        return {"beta": new_beta, "freq": new_freq, "flipped": True}
    return None
