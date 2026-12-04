#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "lattice.h"
#include "potential.h"
#include "tools.h"

int
run(
    int argc,
    char *argv[]
   )
{
    // Write your code here
    // This makes it possible to test
    // 100% of you code
    //
    //
    unsigned int n_atoms=256;
    unsigned int dim = 3;
    double ** positions = create_2D_array(n_atoms, dim);
    
    int N = 4;
    double lattice_param = 3.92;
    double E_pot = 0.0;

    FILE *fp = fopen("energy.csv","w");
    if (fp == NULL) {
        perror("energy.csv");
        return 1;
    }

    fprintf(fp, "step,E_pot,lattice\n");

    for(int i = 0; i<25; i++){
        init_fcc(positions , N, lattice_param );
        E_pot = get_energy_AL( positions , N * lattice_param, n_atoms);
        
        fprintf(fp, "%d,%.17g,%.17g\n", i, E_pot, lattice_param);

        lattice_param += 0.01;
    }
    fclose(fp);

    return 0;
}
