#include <assert.h>
#include <math.h>
#include <stdio.h>
#include "ising.h"
#include "geometry.h"
#include "random.h"
int main(void) {
    const int L=15;
    int *s=create_lattice(L);
    random_generator_init(123,456);
    initialize_lattice(L,s);
    IsingState state;
    assert(ising_state_init(&state,s,L,0.4406867935));
    const double eps[]={0.5,0.1,0.01,0.001};
    for(int k=0;k<4;k++) for(int t=0;t<1000;t++) {
        ising_sweep(s,&state,eps[k]);
        assert(fabs((double)state.M/(L*L)-compute_magnetization_volume(s,L))<1e-12);
        assert(fabs((double)state.E/(L*L)-compute_energy_per_spin(s,L))<1e-12);
    }
    ising_state_free(&state); free_lattice(&s);
    puts("OK: 4000 sweep, osservabili incrementali verificate");
}
