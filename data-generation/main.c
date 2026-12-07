/* main: esegue la simulazione per un solo valore di L e beta passati da riga di
comando e si salvano i risultati */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#include "geometry.h"
#include "ising.h"
#include "random.h"
#include "utils.h"

#define MAX_LEN 200
#define BETA_C 0.4406867935


/* argc: numero di argomenti (incluso il nome del programma)
   argv: array di stringhe con gli argomenti ->
   argv[0] è il nome del programma (es. "./main");
   argv[1] è il primo argomento passato dall’utente (in questo caso L)
   poi beta */

int main(int argc, char *argv[]) {
    if (argc != 3) {
        fprintf(stderr, "Uso: %s <L> <beta>\n", argv[0]);
        return EXIT_FAILURE;
    }

    char *endp = NULL;

    int L = atoi(argv[1]);
    if (L <= 0) {
        fprintf(stderr, "Errore: L deve essere un intero positivo.\n");
        return EXIT_FAILURE;
    }
    double beta = strtod(argv[2], &endp);
    if (endp == argv[2] || !isfinite(beta)) {
        fprintf(stderr, "Errore: beta non valido: '%s'\n", argv[2]);
        return EXIT_FAILURE;
    }

    double m, e, p_lookup[9];
    int step;
    const unsigned long long T = 50000000ULL; // 5 × 10^7 sweep dell'intero reticolo
    const unsigned long long TAU_MAX = 40000ULL/(L*L); // tau_exp per termalizzazione

    // inizializza RNG
    unsigned long initstate = (unsigned long) time(NULL);
    unsigned long initseq = 54;
    random_generator_init(initstate, initseq);

    // prepara cartelle e nomi file
    char base_name[MAX_LEN], out_path[MAX_LEN], sotto_cartella_results[256];
    snprintf(base_name, sizeof(base_name), "L%d_beta%.6f", L, beta);
    snprintf(sotto_cartella_results, sizeof(sotto_cartella_results), "results/%s", base_name);

    create_directory_if_needed("results");
    create_directory_if_needed(sotto_cartella_results);
    generate_unique_filename(sotto_cartella_results, base_name, out_path, MAX_LEN);

    // inizializza lookup Metropolis
    initialize_metropolis_lookup(beta, p_lookup);

    // inizializza reticolo
    int *lattice = create_lattice(L);
    initialize_lattice(L, lattice);

    FILE *fp = fopen(out_path, "w");
    if (!fp) {
        perror("Errore apertura file");
        exit(EXIT_FAILURE);
    }

    // scrive intestazione
    fprintf(fp, "# step\tm\tenergy\n");

    for (step = 0; step < T; step++) {
        metropolis_sweep(lattice, L, beta, p_lookup);

        if ((step >= TAU_MAX) && ((step - TAU_MAX) % 5 == 0)) { /* salva ogni L^2 steps */
            m = compute_magnetization_volume(lattice, L);
            e = compute_energy_per_spin(lattice, L);
            fprintf(fp, "%d\t%.6f\t%.6f\n", step, m, e);
        }
    }

    fclose(fp);
    free_lattice(&lattice);

    return 0;
}

