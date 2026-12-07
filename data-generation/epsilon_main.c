/* epsilon_main.c
 *
 * Studio della dipendenza delle autocorrelazioni da epsilon
 * alla temperatura critica del modello di Ising bidimensionale.
 *
 * Utilizzo uno sweep deterministico del reticolo e aggiorno
 * incrementalmente la magnetizzazione e l'energia.
 */


/* ============================================================
 * 1. LIBRERIE E COSTANTI
 * ============================================================ */

/* Rende disponibili le funzionalità POSIX utilizzate nel programma. */
#define _POSIX_C_SOURCE 200809L

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <errno.h>
#include <math.h>
#include <time.h>
#include <sys/stat.h>

#include "geometry.h"
#include "ising.h"
#include "random.h"

/* Inverso della temperatura critica del modello di Ising 2D. */
#define BETA_C 0.4406867935

/* Intervallo di salvataggio delle osservabili, espresso in sweep. */
#define SAVE_EVERY 10


/* ============================================================
 * 2. FUNZIONI AUSILIARIE
 * ============================================================ */

/* Creo una cartella, se non esiste già.
 * EEXIST indica che il nome specificato esiste già.
 */
static void mkdir_ok(const char *path)
{
    if (mkdir(path, 0755) != 0 && errno != EEXIST) {
        perror(path);
        exit(EXIT_FAILURE);
    }
}


/* Converto una stringa in un intero non negativo,
 * controllando eventuali errori di conversione.
 */
static unsigned long long parse_uint(const char *s)
{
    char *end;

    errno = 0;

    unsigned long long value = strtoull(s, &end, 10);

    if (errno || *s == '-' || end == s || *end) {
        fprintf(stderr, "Invalid integer: %s\n", s);
        exit(EXIT_FAILURE);
    }

    return value;
}


/* ============================================================
 * 3. PROGRAMMA PRINCIPALE
 * ============================================================ */

int main(int argc, char **argv)
{
    /* --------------------------------------------------------
     * 3.1 Lettura e controllo dei parametri
     * -------------------------------------------------------- */

    /* Argomenti passati da riga di comando:
     *
     * argv[0]: nome del programma
     * argv[1]: dimensione del reticolo L
     * argv[2]: probabilità epsilon
     * argv[3]: numero totale di sweep
     * argv[4]: seed del generatore pseudocasuale
     */

    if (argc != 5) {
        fprintf(stderr,
                "Usage: %s L epsilon N_sweep seed\n",
                argv[0]);

        return EXIT_FAILURE;
    }

    char *end;

    unsigned long long side = parse_uint(argv[1]);
    double epsilon = strtod(argv[2], &end);
    unsigned long long T = parse_uint(argv[3]);
    unsigned long long seed = parse_uint(argv[4]);

    /* Verifico la validità dei parametri della simulazione. */
    if (side < 2 ||
        side > 10000 ||
        end == argv[2] ||
        *end ||
        !(epsilon > 0 && epsilon < 1) ||
        T < SAVE_EVERY ||
        T == UINT64_MAX ||
        seed > UINT64_MAX / 2) {

        fprintf(stderr, "Invalid parameters\n");

        return EXIT_FAILURE;
    }

    /* Dimensione del reticolo e numero totale di spin. */
    int L = (int)side;
    int N = L * L;


    /* --------------------------------------------------------
     * 3.2 Inizializzazione del generatore pseudocasuale
     * -------------------------------------------------------- */

    /* Utilizzo il seed sia per inizializzare lo stato del
     * generatore PCG32 sia per identificare il suo stream.
     *
     * In questo modo ogni simulazione è riproducibile e utilizza
     * uno stream distinto quando viene assegnato un seed diverso.
     */

    random_generator_init((unsigned long)seed,
                          (unsigned long)seed);


    /* --------------------------------------------------------
     * 3.3 Inizializzazione del reticolo
     * -------------------------------------------------------- */

    /* Alloco il reticolo di N = L^2 spin. */
    int *s = create_lattice(L);

    /* Inizializzo casualmente gli spin a +1 oppure -1. */
    initialize_lattice(L, s);


    /* --------------------------------------------------------
     * 3.4 Inizializzazione dello stato del modello
     * -------------------------------------------------------- */

    /* Inizializzo le quantità necessarie all'algoritmo:
     *
     * - indici dei primi vicini;
     * - magnetizzazione totale M;
     * - energia totale E;
     * - probabilità di accettazione di Metropolis.
     *
     * Queste operazioni vengono eseguite dal modulo ising.
     */

    IsingState state;

    if (!ising_state_init(&state, s, L, BETA_C)) {
        fprintf(stderr, "Allocation failed\n");

        free_lattice(&s);

        return EXIT_FAILURE;
    }


    /* --------------------------------------------------------
     * 3.5 Creazione delle cartelle e del file dei risultati
     * -------------------------------------------------------- */

    char dir[256];
    char path[512];

    /* Creo le cartelle principali dei risultati. */
    mkdir_ok("../results");
    mkdir_ok("../results/results-epsilon");

    /* Creo una cartella per ciascuna coppia (L, epsilon). */
    snprintf(dir, sizeof dir,
             "../results/results-epsilon/L%d_epsilon%.3f",
             L, epsilon);

    mkdir_ok(dir);

    /* Distinguo le diverse realizzazioni mediante il seed. */
    snprintf(path, sizeof path,
             "%s/L%d_epsilon%.3f_seed%llu.txt",
             dir, L, epsilon, seed);

    /* Apro il file in modalità wx:
     * creo un nuovo file senza sovrascriverne uno già esistente.
     */
    FILE *fp = fopen(path, "wx");

    if (!fp) {
        perror(path);
        return EXIT_FAILURE;
    }

    /* Richiedo un buffer di scrittura da 1 MiB per ridurre
     * il numero di operazioni di scrittura su disco.
     */
    setvbuf(fp, NULL, _IOFBF, 1 << 20);


    /* --------------------------------------------------------
     * 3.6 Scrittura dell'intestazione del file
     * -------------------------------------------------------- */

    /* Registro tutti i parametri necessari a identificare
     * e riprodurre la simulazione.
     */

    fprintf(fp,
            "# L=%d beta=%.10f epsilon=%.17g "
            "seed=%llu sweeps=%llu save_every=%d\n",
            L, BETA_C, epsilon, seed, T, SAVE_EVERY);

    /* Intestazione delle colonne delle osservabili. */
    fprintf(fp, "# step\tm\tenergy\n");


    /* --------------------------------------------------------
     * 3.7 Inizializzazione del monitoraggio dei tempi
     * -------------------------------------------------------- */

    /* Tempo effettivo di utilizzo della CPU. */
    clock_t start = clock();

    /* Tempo reale trascorso durante la simulazione. */
    struct timespec wall_start;
    struct timespec wall_end;

    clock_gettime(CLOCK_MONOTONIC, &wall_start);

    /* Registro l'avanzamento circa ogni 1% della simulazione.
     * Arrotondo l'intervallo all'intero superiore.
     */
    unsigned long long progress_every = T / 100 + (T % 100 != 0);

    /* Registro nel log l'inizio della simulazione. */
    fprintf(stderr,
            "[START] L=%d epsilon=%.3g seed=%llu sweeps=%llu\n",
            L, epsilon, seed, T);

    fflush(stderr);


    /* --------------------------------------------------------
     * 3.8 Ciclo Monte Carlo
     * -------------------------------------------------------- */

    /* Ogni step corrisponde a uno sweep completo del reticolo.
     * I siti vengono visitati deterministicamente, riga per riga.
     */

    for (unsigned long long step = 1; step <= T; ++step) {

        /* Eseguo uno sweep di Metropolis e aggiorno
         * incrementalmente la magnetizzazione e l'energia.
         */
        ising_sweep(s, &state, epsilon);


        /* ....................................................
         * Monitoraggio dell'avanzamento
         * .................................................... */

        if (step % progress_every == 0 || step == T) {

            struct timespec now;

            clock_gettime(CLOCK_MONOTONIC, &now);

            double elapsed =
                (now.tv_sec - wall_start.tv_sec) +
                (now.tv_nsec - wall_start.tv_nsec) * 1e-9;

            fprintf(stderr,
                    "[PROGRESS] L=%d epsilon=%.3g seed=%llu "
                    "%.2f%% (%llu/%llu) wall=%.1f s\n",
                    L, epsilon, seed,
                    100.0 * step / T,
                    step, T, elapsed);

            fflush(stderr);
        }


        /* ....................................................
         * Salvataggio delle osservabili
         * .................................................... */

        /* Salvo magnetizzazione ed energia per spin ogni
         * SAVE_EVERY sweep completi.
         *
         * Non scarto la termalizzazione durante la simulazione:
         * la determinerò successivamente nell'analisi dei dati.
         */

        if (step % SAVE_EVERY == 0) {

#ifdef CHECK_OBSERVABLES

            /* Controllo opzionale degli aggiornamenti incrementali.
             *
             * Attivo questo controllo compilando il programma
             * con l'opzione -DCHECK_OBSERVABLES.
             *
             * Ricalcolo M ed E direttamente dal reticolo e verifico
             * che coincidano con i valori aggiornati durante i flip.
             */

            int64_t mcheck = 0;
            int64_t echeck = 0;

            for (int i = 0; i < L; ++i) {

                for (int j = 0; j < L; ++j) {

                    int a = s[i * L + j];

                    mcheck += a;

                    /* Sommo soltanto i legami verso destra
                     * e verso il basso, evitando doppi conteggi.
                     */
                    echeck -= a * (
                        s[i * L + state.next[j]] +
                        s[state.next[i] * L + j]
                    );
                }
            }

            if (mcheck != state.M || echeck != state.E) {
                fprintf(stderr, "Observable mismatch\n");
                return EXIT_FAILURE;
            }

#endif

            /* Calcolo le osservabili intensive:
             *
             * m = M/N
             * e = E/N
             */

            double m = (double)state.M / N;
            double e = (double)state.E / N;

            /* Salvo le osservabili con sei cifre decimali. */
            if (fprintf(fp, "%llu\t%.6f\t%.6f\n",
                        step, m, e) < 0) {

                perror("write");

                return EXIT_FAILURE;
            }
        }
    }


    /* --------------------------------------------------------
     * 3.9 Calcolo e salvataggio del tempo CPU
     * -------------------------------------------------------- */

    /* Svuoto il buffer di scrittura prima di calcolare
     * il tempo CPU complessivo della simulazione.
     */

    if (fflush(fp) != 0) {
        perror("flush");
        return EXIT_FAILURE;
    }

    double cpu = (double)(clock() - start) / CLOCKS_PER_SEC;

    double cpu_per_sweep = cpu / T;

    /* Registro il tempo CPU nel file dei risultati.
     * completed=1 indica che il ciclo Monte Carlo è terminato.
     */

    fprintf(fp,
            "# cpu_seconds=%.9f "
            "cpu_seconds_per_sweep=%.12g completed=1\n",
            cpu, cpu_per_sweep);


    /* --------------------------------------------------------
     * 3.10 Chiusura del file e liberazione della memoria
     * -------------------------------------------------------- */

    if (fclose(fp) != 0) {
        perror("close");
        return EXIT_FAILURE;
    }

    ising_state_free(&state);

    free_lattice(&s);


    /* --------------------------------------------------------
     * 3.11 Riepilogo finale della simulazione
     * -------------------------------------------------------- */

    /* Calcolo il tempo reale complessivamente trascorso. */
    clock_gettime(CLOCK_MONOTONIC, &wall_end);

    double wall =
        (wall_end.tv_sec - wall_start.tv_sec) +
        (wall_end.tv_nsec - wall_start.tv_nsec) * 1e-9;

    /* Registro nel log il completamento della simulazione. */
    fprintf(stderr, "[COMPLETED] wall=%.3f s\n", wall);

    printf("L=%d epsilon=%.3f seed=%llu CPU=%.3f s -> %s\n",
           L, epsilon, seed, cpu, path);

    return EXIT_SUCCESS;
}
