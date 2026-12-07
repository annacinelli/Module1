#!/usr/bin/env bash

# Esegue più simulazioni indipendenti del modello di Ising
# per studiare la dipendenza dell'autocorrelazione da epsilon.

set -euo pipefail

# Mi sposto nella cartella contenente lo script.
cd -- "$(dirname -- "$0")"


# ============================================================
# 1. PARAMETRI DELLE SIMULAZIONI
# ============================================================

# Parametri passati da riga di comando e rispettivi valori di default.
workers=${1:-1}          # Numero massimo di processi contemporanei
sweeps=${2:-10000000}    # Numero di sweep per realizzazione
replicas=${3:-5}         # Numero di realizzazioni indipendenti
seed=${4:-3000}          # Valore iniziale per l'assegnazione dei seed

# Dimensioni del reticolo e valori di epsilon da analizzare.
L_values=(60 80)
epsilon_values=(0.5 0.1 0.01 0.001)


# ============================================================
# 2. CONTROLLO DEI PARAMETRI
# ============================================================

# Verifico che workers, sweeps e replicas siano interi positivi.
for value in "$workers" "$sweeps" "$replicas"; do
    if [[ ! $value =~ ^[1-9][0-9]*$ ]]; then
        echo "Errore: richiesto un intero positivo." >&2
        exit 1
    fi
done

# Verifico che il seed sia un intero non negativo.
if [[ ! $seed =~ ^(0|[1-9][0-9]*)$ ]]; then
    echo "Errore: seed non valido." >&2
    exit 1
fi

# Poiché salvo una misura ogni 10 sweep, richiedo
# che il numero totale di sweep sia un multiplo di 10.
if (( sweeps < 10 || sweeps % 10 != 0 )); then
    echo "Errore: il numero di sweep deve essere un multiplo positivo di 10." >&2
    exit 1
fi


# ============================================================
# 3. COMPILAZIONE DEL PROGRAMMA C
# ============================================================

# Compilo il programma collegando i sorgenti necessari.
# Le opzioni -O3, -march=native e -flto ottimizzano
# l'eseguibile per la macchina sulla quale viene compilato.

gcc -Wall -Wextra -O3 -march=native -flto -Iinclude \
    epsilon_main.c \
    src/ising.c \
    src/geometry.c \
    src/random.c \
    src/pcg32min.c \
    -lm -o epsilon_main


# ============================================================
# 4. CREAZIONE DELLA CARTELLA DEI LOG
# ============================================================

# Creo una nuova cartella di log per ogni esecuzione dello script,
# evitando di sovrascrivere i log delle esecuzioni precedenti.

mkdir -p ../results/logs/epsilon

LOG_DIR=$(mktemp -d \
    "../results/logs/epsilon/run_$(date +%Y%m%d_%H%M%S)_XXXXXX")

# Rendo il percorso disponibile ai processi figli.
export LOG_DIR


# ============================================================
# 5. RIEPILOGO DELLE SIMULAZIONI
# ============================================================

total_simulations=$(( ${#L_values[@]} * ${#epsilon_values[@]} * replicas ))

echo "========================================"
echo "Studio di epsilon"
echo "========================================"
echo "L:                  ${L_values[*]}"
echo "Epsilon:            ${epsilon_values[*]}"
echo "Sweep:              $sweeps"
echo "Realizzazioni:      $replicas"
echo "Processi paralleli: $workers"
echo "Simulazioni totali: $total_simulations"
echo "Primo seed:         $((seed + 1))"
echo "Ultimo seed:        $((seed + total_simulations))"
echo "Cartella dei log:   $LOG_DIR"
echo "========================================"


# ============================================================
# 6. GENERAZIONE ED ESECUZIONE DELLE SIMULAZIONI
# ============================================================

# Per ogni realizzazione considero tutte le combinazioni
# di L ed epsilon, assegnando un seed distinto a ogni simulazione.

{
    for ((r=1; r<=replicas; r++)); do

        for L in "${L_values[@]}"; do

            for eps in "${epsilon_values[@]}"; do

                seed=$((seed + 1))

                printf '%s %s %s %s\n' \
                    "$L" "$eps" "$sweeps" "$seed"

            done

        done

    done

# Passo quattro argomenti alla volta a epsilon_main mediante xargs.
# L'opzione -P specifica il numero massimo di processi contemporanei.
# Quando una simulazione termina, viene avviata quella successiva.

} | xargs -r -n 4 -P "$workers" bash -c '

    L=$1
    eps=$2
    sweeps=$3
    seed=$4

    # File di log associato alla singola simulazione.
    log="$LOG_DIR/L${L}_epsilon${eps}_seed${seed}.log"

    # Eseguo la simulazione e salvo nel log sia stdout sia stderr.
    ./epsilon_main "$L" "$eps" "$sweeps" "$seed" > "$log" 2>&1

    # Memorizzo il codice di uscita del programma.
    rc=$?

    # Stampo nel terminale un riepilogo al termine della simulazione.
    if (( rc == 0 )); then
        printf "[COMPLETED] L=%s epsilon=%s seed=%s\n" \
            "$L" "$eps" "$seed"
    else
        printf "[ERROR] L=%s epsilon=%s seed=%s exit=%s log=%s\n" \
            "$L" "$eps" "$seed" "$rc" "$log" >&2
    fi

    exit "$rc"

' _


# ============================================================
# 7. TERMINE DELLE SIMULAZIONI
# ============================================================

echo "========================================"
echo "Tutte le simulazioni sono terminate correttamente."
echo "Log disponibili in: $LOG_DIR"
echo "========================================"
