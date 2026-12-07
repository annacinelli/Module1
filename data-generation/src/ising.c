// ising.c
// update Metropolis locale, energia della configurazione

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include "ising.h"
#include "random.h"
#include "geometry.h"


/* una lookup table è un array che contiene valori precalcolati, si calcolano una volta all'inizio della simulazione */
void initialize_metropolis_lookup(double beta, double *p_lookup) {

    /* k qui è E' - E */
    p_lookup[4] = exp(-4.0 * beta);
    p_lookup[8] = exp(-8.0 * beta);
}


/* calcolo efficiente della differenza di energia delle due configurazioni: E' - E */
int energy_difference(int *lattice, int s_r,  int L, int i, int j){
    int up, down, left, right, S_r;

    /* valori dei 4 vicini, condizioni periodiche: ogni sito ha sempre 4 vicini, anche se si trova su un bordo */
    up = lattice[((i - 1 + L) % L) * L + j];
    down = lattice[((i + 1) % L) * L + j];
    left = lattice[i * L + ((j - 1 + L) % L)];
    right = lattice[i * L + ((j + 1) % L)];

    S_r = up + down + left + right;

    return 2* s_r * S_r; /* ritorna la differenza in energia */

}


/* update Metropolis di tutto il reticolo, uno step di simulazione */
void metropolis_sweep(int *lattice, int L, double beta, double *p_lookup) {
    (void)beta;
    double epsilon, w;
    int i, j, trial, k;

    /* scorro (sweep) il reticolo in modo deterministico */
    for (i = 0; i < L; i++) {
        for (j = 0; j < L; j++) {

        /* calcolo un valore di epsilon in (0,1) */
        epsilon = random_generator_doublenorm_open();

        if (epsilon < 0.5) /* probabilità di saltare il sito: 0.5 */
           continue; /* configurazione iniziale */
        else {
           trial = (lattice[i*L + j] == -1) ? 1 : -1; /* flip dello spin in posizione i,j */

            k = energy_difference(lattice, lattice[i*L + j], L, i, j);
            if (k <= 0)
                lattice[i * L + j] = trial; /* accettata, modifico il reticolo e vado al prossimo punto del lattice */
            else {
                w = random_generator_doublenorm_1open(); /* in [0,1) */
                if (p_lookup[k] >= w) 
                    lattice[i * L + j] = trial; /* accetto e modifico il reticolo */ 
                }
            }
        }
    }
}


/* update Metropolis di un punto (i, j) del reticolo, uno step di simulazione per la stima di tau_exp */
void metropolis_sweep_single_update(int *lattice, int L, double beta, double *p_lookup, int i, int j) {
    (void)beta;
    double epsilon, w;
    int trial, k;

    /* calcolo un valore di epsilon in (0,1) */
    epsilon = random_generator_doublenorm_open();

    if (epsilon >= 0.5) {
        trial = (lattice[i*L + j] == -1) ? 1 : -1; /* flip dello spin in posizione i,j */

        k = energy_difference(lattice, lattice[i*L + j], L, i, j);
        if (k <= 0)
            lattice[i * L + j] = trial; /* accettata, modifico il reticolo e vado al prossimo punto del lattice */
        else {
            w = random_generator_doublenorm_1open(); /* in [0,1) */
            if (p_lookup[k] >= w) 
                lattice[i * L + j] = trial; /* accetto e modifico il reticolo */ 
        }
    }
}


/* calcolo della magnetizzazione e energia per unità di volume, utile per il salvataggio dei dati */
double compute_magnetization_volume(int *lattice, int L) {
    int i, j, sum = 0;

    for (i = 0; i < L; i++) {
        for (j = 0; j < L; j++) {
            sum += lattice[i * L + j];
        }
    }

    return (double)sum / (L * L);
}

double compute_energy_per_spin(int *lattice, int L) {
    int sum = 0, i, j, right, down;

    for (i = 0; i < L; i++) { 
        for (j = 0; j < L; j++){

            /* condizioni periodiche: somma solo verso destra e in basso, si evitano i doppi conteggi */
            right = lattice[i * L + ((j + 1) % L)];
            down  = lattice[((i + 1) % L) * L + j];

            sum += lattice[i * L + j] * right;
            sum += lattice[i * L + j] * down;
        }
    }

    return -((double)sum) / (L * L);
}

/* Stato delle osservabili e indici periodici, inizializzati una sola volta. */
int ising_state_init(IsingState *state, const int *s, int L, double beta) {
    state->L=L;
    state->prev=malloc((size_t)L*sizeof(int));
    state->next=malloc((size_t)L*sizeof(int));
    if (!state->prev || !state->next) {
        free(state->prev); free(state->next); return 0;
    }
    for(int i=0;i<L;++i) {
        state->prev[i]=(i+L-1)%L; state->next[i]=(i+1)%L;
    }
    state->M=0; state->E=0;
    for(int i=0;i<L;++i) for(int j=0;j<L;++j) {
        int a=s[i*L+j]; state->M+=a;
        state->E-=a*(s[i*L+state->next[j]]+s[state->next[i]*L+j]);
    }
    state->p4=exp(-4*beta); state->p8=exp(-8*beta);
    return 1;
}

/* Sweep deterministico: epsilon è la probabilità di non proporre il flip.
   Delta E si calcola usando lo spin PRIMA del flip. */
void ising_sweep(int *s, IsingState *state, double epsilon) {
    const int L=state->L;
    const int *prev=state->prev, *next=state->next;
    int64_t M=state->M,E=state->E;
    const double p4=state->p4,p8=state->p8;
    for(int i=0;i<L;++i) for(int j=0;j<L;++j) {
        if(random_generator_doublenorm_open()<epsilon) continue;
        int idx=i*L+j, old=s[idx];
        int dE=2*old*(s[prev[i]*L+j]+s[next[i]*L+j]+s[i*L+prev[j]]+s[i*L+next[j]]);
        if(dE<=0 || random_generator_doublenorm_1open()<(dE==4?p4:p8)) {
            s[idx]=-old; M-=2*old; E+=dE;
        }
    }
    state->M=M; state->E=E;
}

void ising_state_free(IsingState *state) {
    free(state->prev); free(state->next);
    state->prev=NULL; state->next=NULL;
}
