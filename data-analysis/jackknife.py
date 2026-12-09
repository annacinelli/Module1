import numpy as np
from blocking import block_sums


def blocked_jackknife(primaries, secondary_func, k):
    """Jackknife delete-one-block. Le primarie sono serie temporali allineate.

    secondary_func deve operare anche su array NumPy. Restituisce la stima
    sul campione intero utilizzato e l'errore jackknife (non bias-corrected).
    """
    xs = [np.asarray(x, dtype=float) for x in primaries]
    if not xs or len({len(x) for x in xs}) != 1:
        raise ValueError('Le serie primarie devono avere la stessa lunghezza')
    sums = [block_sums(x, k) for x in xs]
    M = len(sums[0])
    totals = [s.sum() for s in sums]
    central = secondary_func(*(s/(M*k) for s in totals))
    # Rimuovo lo stesso blocco da tutte le primarie mediante sottrazione.
    leave = [(s-b)/((M-1)*k) for s,b in zip(totals,sums)]
    values = np.asarray(secondary_func(*leave), dtype=float)
    if values.shape != (M,) or not np.isfinite(values).all() or not np.isfinite(central):
        raise ValueError('Osservabile secondaria non definita')
    error = np.sqrt((M-1)/M * np.sum((values-values.mean())**2))
    return float(central), float(error)
