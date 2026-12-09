import numpy as np


def block_sums(data, k):
    """Somme di blocchi contigui: k = misure per blocco, M = N // k."""
    x = np.asarray(data, dtype=float)
    if x.ndim != 1 or not isinstance(k, (int, np.integer)) or k < 1:
        raise ValueError('Serie monodimensionale e k intero positivo richiesti')
    M = len(x) // k
    if M < 2:
        raise ValueError('Servono almeno due blocchi')
    return x[:M*k].reshape(M, k).sum(axis=1)


def blocking(data, k):
    """Media e errore standard della media, con blocchi di k misure."""
    means = block_sums(data, k) / k
    return float(means.mean()), float(means.std(ddof=1) / np.sqrt(len(means)))
