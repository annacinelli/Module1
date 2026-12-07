#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <string.h>
#include "utils.h"

/* serve a generare gli L e i beta da aggiungere nel file params.txt, va fatto una volta sola */


int main(int argc, char *argv[]) {
    /* si deve passare almeno un valore di L: L 10 20 40 */
    if (argc < 2) {
        fprintf(stderr, "Uso: %s L1 [L2 ...]\n", argv[0]);
        return EXIT_FAILURE;
    }

    FILE *fp = fopen("params.txt", "a"); /* append mode, se il file non esiste viene creato, se esiste 
    le nuove righe vengono aggiunte in fondo */
    if (!fp) {
        perror("Errore apertura params.txt");
        return EXIT_FAILURE;
    }

    /* loop sugli L passati da riga di comando */
    for (int i = 1; i < argc; i++) {
        int L = atoi(argv[i]); /* atoi converte in intero */
        if (L <= 0) {
            fprintf(stderr, "Valore L non valido: %s\n", argv[i]);
            continue;
        }
        /* se già presente nel file si salta */
        if (L_already_in_file(L)) {
            printf("L=%d già presente in %s, salto.\n", L, "params.txt");
            continue;
        }

        /* altrimenti si generano i valori di beta */
        int num_beta;
        double *betas = generate_beta_range(L, &num_beta);
        for (int b = 0; b < num_beta; b++) {
            fprintf(fp, "%d\t%.6f\n", L, betas[b]);
        }
        free(betas);

        printf("Aggiunto L=%d a %s\n", L, "params.txt");
    }

    fclose(fp);
    return EXIT_SUCCESS;
}
