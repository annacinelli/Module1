/* Genera una griglia nuova, senza modificare i vecchi params.txt. */
#include <stdio.h>
#include <stdlib.h>
#define BETA_C 0.4406867935
#define NUM_BETA 40

int main(void) {
    /* Ordine decrescente: avvio prima le simulazioni più costose. */
    const int sizes[] = {100, 90, 80, 70, 60, 50, 40, 20};
    for (size_t j = 0; j < sizeof sizes / sizeof sizes[0]; ++j) {
        int L = sizes[j];
        /* 40 punti equidistanti e un punto aggiuntivo a beta_c. */
        for (int i = 0; i < NUM_BETA; ++i) {
            if (i == NUM_BETA / 2)
                printf("%d\t%.10f\n", L, BETA_C);
            double beta = BETA_C + (-1.0 + 2.0*i/(NUM_BETA-1))/L;
            printf("%d\t%.10f\n", L, beta);
        }
    }
    return ferror(stdout) ? EXIT_FAILURE : EXIT_SUCCESS;
}
