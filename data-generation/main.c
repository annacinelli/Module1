// main.c
// Simulazioni definitive del modello di Ising 2D per il finite-size scaling
// Sweep deterministico del reticolo; aggiornamento incrementale di magnetizzazione ed energia

/* rende disponibili le funzionalità POSIX utilizzate dal programma */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <limits.h>
#include <inttypes.h>
#include <errno.h>
#include <math.h>
#include <time.h>
#include <sys/stat.h>
#include "geometry.h"
#include "ising.h"
#include "random.h"

/* Parametri fissati dallo studio preliminare. */
#define EPSILON 0.01
#define NTH 10000ULL
#define SAVE_EVERY 10

/* crea la cartella se non esiste già; EEXIST indica che il nome esiste già */
static void mkdir_ok(const char *path) {
    if (mkdir(path, 0755) != 0 && errno != EEXIST) {
        perror(path); exit(EXIT_FAILURE);
    }
}

/* converte una stringa in un intero non negativo, controllando eventuali errori di conversione */
static unsigned long long parse_uint(const char *s) {
    char *end; errno = 0;
    unsigned long long v = strtoull(s, &end, 10);
    if (errno || *s == '-' || end == s || *end) {
        fprintf(stderr, "Invalid integer: %s\n", s); exit(EXIT_FAILURE);
    }
    return v;
}

/* argc: numero di argomenti, incluso il nome del programma; argv contiene le stringhe:
   argv[1] = L, argv[2] = beta, argv[3] = numero di sweep di produzione, argv[4] = seed */
int main(int argc, char **argv) {
    if (argc != 5) {
        fprintf(stderr, "Usage: %s L beta N_prod seed\n", argv[0]);
        return EXIT_FAILURE;
    }
    /* lettura dei parametri da terminale e controllo della loro validità */
    unsigned long long side = parse_uint(argv[1]);
    char *end;
    double beta = strtod(argv[2], &end);
    const double epsilon = EPSILON;
    unsigned long long N_prod = parse_uint(argv[3]), seed = parse_uint(argv[4]);
    if (side < 2 || side > 10000 || end == argv[2] || *end ||
        !(beta > 0 && isfinite(beta)) || N_prod == 0 || N_prod % SAVE_EVERY != 0 || N_prod >= ULLONG_MAX - NTH ||
        seed > UINT64_MAX/2) {
        fprintf(stderr, "Invalid parameters\n"); return EXIT_FAILURE;
    }
    const unsigned long long T = NTH + N_prod;
    /* N = numero totale di spin; uso il seed anche per identificare lo stream PCG32,
       così ogni simulazione ha una sequenza riproducibile e uno stream distinto */
    int L = (int)side, N = L*L;
    random_generator_init((unsigned long)seed, (unsigned long)seed);
    /* alloco il reticolo e inizializzo gli spin randomicamente a +1 o -1 */
    int *s = create_lattice(L);
    initialize_lattice(L, s);
    /* Inizializzo le osservabili e i vicini tramite il modulo ising. */
    IsingState state;
    if (!ising_state_init(&state,s,L,beta)) {
        fprintf(stderr,"Allocation failed\n"); free_lattice(&s); return EXIT_FAILURE;
    }
    /* creo le cartelle dei risultati, una per ciascuna coppia L, beta;
       il seed nel nome del file distingue le diverse realizzazioni */
    char dir[256], path[512];
    mkdir_ok("../results"); mkdir_ok("../results/results-fss");
    snprintf(dir,sizeof dir,"../results/results-fss/L%d_beta%.10f",L,beta);
    mkdir_ok(dir);
    snprintf(path,sizeof path,"%s/L%d_beta%.10f_seed%llu.txt",dir,L,beta,seed);
    /* wx: apre il file in scrittura soltanto se non esiste già, evitando sovrascritture */
    FILE *fp=fopen(path,"wx");
    if (!fp) { perror(path); return EXIT_FAILURE; }
    /* buffer di 1 MiB per ridurre le operazioni di scrittura su disco */
    setvbuf(fp,NULL,_IOFBF,1<<20);
    /* scrivo i parametri della simulazione e le intestazioni delle colonne */
    fprintf(fp,"# L=%d beta=%.10f epsilon=%.17g seed=%llu sweeps=%llu production_sweeps=%llu Nth=%llu save_every=%d\n",L,beta,epsilon,seed,T,N_prod,NTH,SAVE_EVERY);
    fprintf(fp,"# step\tm\tenergy\n");
    /* misuro il tempo CPU del ciclo di simulazione, compreso il salvataggio dei dati */
    clock_t start=clock();
    struct timespec wall_start, wall_end;
    clock_gettime(CLOCK_MONOTONIC,&wall_start);
    unsigned long long progress_every=T/100+(T%100!=0);
    fprintf(stderr,"[START] L=%d beta=%.10f seed=%llu sweeps=%llu\n",L,beta,seed,T);
    fflush(stderr);
    /* uno step corrisponde a uno sweep completo, non a un singolo aggiornamento locale;
       scorro il reticolo in modo deterministico, riga per riga */
    for (unsigned long long step=1; step<=T; ++step) {
        ising_sweep(s,&state,epsilon);
        /* Avanzamento nel log, al massimo circa 100 messaggi. */
        if (step % progress_every == 0 || step == T) {
            struct timespec now;
            clock_gettime(CLOCK_MONOTONIC,&now);
            double elapsed=(now.tv_sec-wall_start.tv_sec)+(now.tv_nsec-wall_start.tv_nsec)*1e-9;
            fprintf(stderr,"[PROGRESS] L=%d beta=%.10f seed=%llu %.2f%% (%llu/%llu) wall=%.1f s\n",
                    L,beta,seed,100.0*step/T,step,T,elapsed);
            fflush(stderr);
        }
        /* Salvo solo nella fase di produzione, dopo NTH sweep di termalizzazione. */
        if (step > NTH && (step - NTH) % SAVE_EVERY == 0) {
/* controllo opzionale (compilare con -DCHECK_OBSERVABLES): ricalcolo M ed E
   dal reticolo per verificare che coincidano con gli aggiornamenti incrementali */
#ifdef CHECK_OBSERVABLES
            int64_t mcheck=0,echeck=0;
            for(int i=0;i<L;++i) for(int j=0;j<L;++j) {
                int a=s[i*L+j]; mcheck+=a; echeck-=a*(s[i*L+state.next[j]]+s[state.next[i]*L+j]);
            }
            if(mcheck!=state.M || echeck!=state.E) { fprintf(stderr,"Observable mismatch\n"); return EXIT_FAILURE; }
#endif
            if (fprintf(fp,"%llu\t%.6f\t%.6f\n",step,(double)state.M/N,(double)state.E/N)<0) { perror("write"); return EXIT_FAILURE; }
        }
    }
    /* svuoto il buffer, calcolo il tempo CPU totale e quello medio per sweep;
       completed=1 indica che il ciclo di simulazione è terminato */
    if (fflush(fp)!=0) { perror("flush"); return EXIT_FAILURE; }
    double cpu=(double)(clock()-start)/CLOCKS_PER_SEC;
    fprintf(fp,"# cpu_seconds=%.9f cpu_seconds_per_sweep=%.12g completed=1\n",cpu,cpu/T);
    if (fclose(fp)!=0) { perror("close"); return EXIT_FAILURE; }
    /* chiudo il file, libero la memoria allocata e stampo un riepilogo nel terminale */
    ising_state_free(&state); free_lattice(&s);
    clock_gettime(CLOCK_MONOTONIC,&wall_end);
    double wall=(wall_end.tv_sec-wall_start.tv_sec)+(wall_end.tv_nsec-wall_start.tv_nsec)*1e-9;
    fprintf(stderr,"[COMPLETED] wall=%.3f s\n",wall);
    printf("L=%d beta=%.10f seed=%llu CPU=%.3f s -> %s\n",L,beta,seed,cpu,path);
    return EXIT_SUCCESS;
}
