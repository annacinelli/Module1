#ifndef ISING_H
#define ISING_H
#include <stdint.h>
/* Interfaccia originale: p_lookup deve contenere almeno 9 elementi. */
void initialize_metropolis_lookup(double beta, double *p_lookup);
int energy_difference(int *lattice, int s_r, int L, int i, int j);
void metropolis_sweep(int *lattice, int L, double beta, double *p_lookup);
void metropolis_sweep_single_update(int *lattice, int L, double beta, double *p_lookup, int i, int j);
double compute_magnetization_volume(int *lattice, int L);
double compute_energy_per_spin(int *lattice, int L);
/* Interfaccia ottimizzata per le nuove simulazioni. */
typedef struct {
    int L, *prev, *next;
    int64_t M, E;
    double p4,p8;
} IsingState;
int ising_state_init(IsingState *state, const int *s, int L, double beta);
void ising_sweep(int *s, IsingState *state, double epsilon);
void ising_state_free(IsingState *state);
#endif
