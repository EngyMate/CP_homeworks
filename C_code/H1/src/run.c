#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "lattice.h"
#include "potential.h"
#include "tools.h"
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <time.h>
#include <stdbool.h>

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
    //
    //
    const gsl_rng_type * T;
    gsl_rng * r;

    gsl_rng_env_setup();

    T = gsl_rng_default;
    r = gsl_rng_alloc(T);

    time_t seed = time(NULL);
    gsl_rng_set(r, seed);

    unsigned int n_atoms=256;
    unsigned int dim = 3;
    double **positions = create_2D_array(n_atoms, dim);
    double **force  = create_2D_array(n_atoms, dim);
    double **velocities  = create_2D_array(n_atoms, dim);
    double **acceleration  = create_2D_array(n_atoms, dim);

    double potential = 0.0; 
    double virial = 0.0; 

    double delta=0.0;
    int N = 4;
    double lattice_param = 3.92;
    double E_pot = 0.0;
    double dt = 0.005;
    double m_al=26.9815 / 9649.0;
    double total_kinetic_energy = 0.0;
    double temperature = 0.0;
    int simulation_steps = 40000;
    const double k_B = 8.617333262e-5;     /* eV/K */
    char fname[100];
    int i, k, n,j = 0;
    
    int task = 4;

    //TASK 1
    if(task == 1){
        FILE *fp = fopen("energy.csv","w");
        if (fp == NULL) {
            perror("energy.csv");
            return 1;
        }
        fprintf(fp, "step,E_pot,lattice\n");
        for(i = 0; i<25; i++){
            init_fcc(positions , N, lattice_param );
            E_pot = get_energy_AL( positions , N * lattice_param, n_atoms);
            fprintf(fp, "%d,%.17g,%.17g\n", i, E_pot, lattice_param);
            lattice_param += 0.01;
        }
        fclose(fp);
    }

    //TASK 2
    if(task == 2){
        bool choosen = true;

        if (!choosen){
            double delta_ts[6] = {0.0005, 0.001, 0.005, 0.01, 0.02, 0.04};
            int reps = 0;
            for (reps = 0; reps<6;reps++){
                dt = delta_ts[reps];
                simulation_steps = (int)round(15/dt);

                snprintf(fname, sizeof fname, "Data/task_2_%d.csv", reps+1);
                FILE *fp2 = fopen(fname,"w");
            
                fprintf(fp2, "step,time,potential,kinetic,totenergy,temp\n");

                lattice_param = 4.03;

                init_fcc(positions , N, lattice_param);
                for(k=0; k<n_atoms; k++){
                        for(int l=0; l<dim; l++){
                            delta = 0.065 * lattice_param  * (2.0 * gsl_rng_uniform(r) - 1.0);
                            *(*(positions + k)+l) += delta;
                            *(*(velocities + k)+l) = 0;
                        }
                }
                calculate(&potential, &virial, force, positions, N * lattice_param, n_atoms);
                for(i = 0; i<simulation_steps; i++){
                    for(n=0; n<n_atoms; n++){
                        for(j=0; j<dim; j++){
                            *(*(velocities+n)+j) += 0.5 * dt * *(*(force + n)+j) / m_al;
                            *(*( positions+n)+j) += *(*(velocities + n)+j) * dt;
                        }
                    }

                    calculate(&potential, NULL, force, positions, N * lattice_param, n_atoms);

                    total_kinetic_energy = 0.0;

                    for(n=0; n<n_atoms; n++){
                        for(j=0; j<dim; j++){
                            *(*(velocities+n)+j) += 0.5 *dt * *(*(force + n)+j) / m_al;
                            total_kinetic_energy += *(*(velocities+n)+j) * *(*(velocities+n)+j);
                        }
                    }

                    total_kinetic_energy = total_kinetic_energy * m_al/2;
                    temperature = total_kinetic_energy * 2/(n_atoms*k_B*3);
                    fprintf(fp2, "%d,%.6g,%.17g,%.17g,%.17g,%.17g\n", i,i*dt, potential, total_kinetic_energy, total_kinetic_energy + potential, temperature);

                }
                fclose(fp2);

                } 
            }else{
                dt = 0.005;
                simulation_steps = (int)round(125.0/dt);
                FILE *fp2_1 = fopen("Data/task_2.csv","w");
            
                fprintf(fp2_1, "step,time,potential,kinetic,totenergy,temp\n");

                lattice_param = 4.03;

                init_fcc(positions , N, lattice_param);
                for(k=0; k<n_atoms; k++){
                        for(int l=0; l<dim; l++){
                            delta = 0.065 * lattice_param  * (2.0 * gsl_rng_uniform(r) - 1.0);
                            *(*(positions + k)+l) += delta;
                            *(*(velocities + k)+l) = 0;
                        }
                }
                calculate(&potential, &virial, force, positions, N * lattice_param, n_atoms);
                for(i = 0; i<simulation_steps; i++){
                    for(n=0; n<n_atoms; n++){
                        for(j=0; j<dim; j++){
                            *(*(velocities+n)+j) += 0.5 * dt * *(*(force + n)+j) / m_al;
                            *(*( positions+n)+j) += *(*(velocities + n)+j) * dt;
                        }
                    }

                    calculate(&potential, NULL, force, positions, N * lattice_param, n_atoms);

                    total_kinetic_energy = 0.0;

                    for(n=0; n<n_atoms; n++){
                        for(j=0; j<dim; j++){
                            *(*(velocities+n)+j) += 0.5 *dt * *(*(force + n)+j) / m_al;
                            total_kinetic_energy += *(*(velocities+n)+j) * *(*(velocities+n)+j);
                        }
                    }

                    total_kinetic_energy = total_kinetic_energy * m_al/2;
                    temperature = total_kinetic_energy * 2/(n_atoms*k_B*3);
                    fprintf(fp2_1, "%d,%.6g,%.17g,%.17g,%.17g,%.17g\n", i,i*dt, potential, total_kinetic_energy, total_kinetic_energy + potential, temperature);
                }
                fclose(fp2_1);


        }
    }
    // TASK 3
    double T_eq = 773.15; //K
    double P_eq = 1 / 1.602177e6; //eV/Å³
    double alpha_T = 0.0;
    double alpha_P = 0.0;
    double tau_T=1;
    double tau_P = 1;
    double kappa_T = 160.2177 / 76;
    double pressure = 0.0;
    double abs_force = 0.0; 
    if(task == 3){
        FILE *fp3 = fopen("task_3_eq.csv","w");
        fprintf(fp3, "step,time,temp,pressure,a\n");
        FILE *fp4 = fopen("task_3_prod.csv","w");
        int atoms[] = {0, 50, 100, 150, 200};
        FILE *fp4_xyz = fopen("atoms_task3.extxyz", "w");

        fprintf(fp4, "step,time,temp,pressure,totenergy,prod,force");
        for (n = 0; n < 5; n++) {
            fprintf(fp4, ",x%d,y%d,z%d", atoms[n], atoms[n], atoms[n]);
        }
        fprintf(fp4, "\n"); 

        lattice_param = 4.03;

        init_fcc(positions , N, lattice_param);
        for(k=0; k<n_atoms; k++){
                for(int l=0; l<dim; l++){
                    delta = 0.065 * lattice_param  * (2.0 * gsl_rng_uniform(r) - 1.0);
                    *(*(positions + k)+l) += delta;
                    *(*(velocities + k)+l) = 0;
                }
        }
        calculate(&potential, &virial, force, positions, N * lattice_param, n_atoms);
    
        double L =  N * lattice_param;
        pressure = (n_atoms * k_B * temperature + virial) / (L*L*L);
        simulation_steps = 5000;
        for(i = 0; i<simulation_steps; i++){
            for(n=0; n<n_atoms; n++){
                for(j=0; j<dim; j++){
                    *(*(velocities+n)+j) += 0.5 * dt * *(*(force + n)+j) / m_al;
                    *(*( positions+n)+j) += *(*(velocities + n)+j) * dt;
                }
            }

            calculate(&potential, &virial, force, positions, L, n_atoms);

            total_kinetic_energy = 0.0;

            for(n=0; n<n_atoms; n++){
                for(j=0; j<dim; j++){
                    *(*(velocities+n)+j) += 0.5 *dt * *(*(force + n)+j) / m_al;
                    total_kinetic_energy += *(*(velocities+n)+j) * *(*(velocities+n)+j);
                }
            }

            total_kinetic_energy = total_kinetic_energy * m_al/2;
            temperature = total_kinetic_energy * 2/(n_atoms*k_B*3);
            pressure = (n_atoms * k_B * temperature + virial) / (L*L*L);

                        
            alpha_T = 1 + (2*dt/tau_T) * (T_eq - temperature) / temperature;
            alpha_P = 1 - (kappa_T*dt/tau_P) * (P_eq - pressure);


            for(n=0; n<n_atoms; n++){
                for(j=0; j<dim; j++){
                    *(*(velocities+n)+j) = sqrt(alpha_T) * *(*(velocities+n)+j);
                    *(*( positions+n)+j) = cbrt(alpha_P) * *(*( positions+n)+j);
                    }
            }
            L = cbrt(alpha_P) * L;

            abs_force = sqrt(force[0][0]*force[0][0] + force[0][1]*force[0][1] + force[0][2]*force[0][2]);

            fprintf(fp3, "%d,%.6g,%.8g,%.8g,%.8g\n",                     
            i, i*dt, temperature, pressure * 1.602177e6, L / N);
            fprintf(fp4, "%d,%.6g,%.8g,%.8g,%.12g,%d,%.17g",
            i, i*dt, temperature, pressure * 1.602177e6,
                total_kinetic_energy + potential, 0,abs_force );
            for (n = 0; n < 5; n++) {
                int p = atoms[n];
                fprintf(fp4, ",%.8g,%.8g,%.8g",
                    positions[p][0], positions[p][1], positions[p][2]);
                }
            fprintf(fp4, "\n");
            write_xyz(fp4_xyz, "Al", positions, velocities, L, n_atoms);


            }
            
        simulation_steps = 100000;
               
        calculate(&potential, &virial, force, positions, L, n_atoms);

        for(i = 0; i<simulation_steps; i++){
            for(n=0; n<n_atoms; n++){
                for(j=0; j<dim; j++){
                    *(*(velocities+n)+j) += 0.5 * dt * *(*(force + n)+j) / m_al;
                    *(*( positions+n)+j) += *(*(velocities + n)+j) * dt;
                }
            }

            calculate(&potential, &virial, force, positions, L, n_atoms);

            total_kinetic_energy = 0.0;

            for(n=0; n<n_atoms; n++){
                for(j=0; j<dim; j++){
                    *(*(velocities+n)+j) += 0.5 *dt * *(*(force + n)+j) / m_al;
                    total_kinetic_energy += *(*(velocities+n)+j) * *(*(velocities+n)+j);
                }
            }

            total_kinetic_energy = total_kinetic_energy * m_al/2;
            temperature = total_kinetic_energy * 2/(n_atoms*k_B*3);
            pressure = (n_atoms * k_B * temperature + virial) / (L*L*L);
            abs_force = sqrt(force[0][0]*force[0][0] + force[0][1]*force[0][1] + force[0][2]*force[0][2]);

            fprintf(fp4, "%d,%.6g,%.8g,%.8g,%.12g,%d,%.17g",
            i, i*dt, temperature, pressure * 1.602177e6,
                total_kinetic_energy + potential, 1, abs_force);
            for (n = 0; n < 5; n++) {
                int p = atoms[n];
                fprintf(fp4, ",%.8g,%.8g,%.8g",
                    positions[p][0], positions[p][1], positions[p][2]);
                }
            fprintf(fp4, "\n");

            write_xyz(fp4_xyz, "Al", positions, velocities, L, n_atoms);

            }
            

        fclose(fp4_xyz);
        fclose(fp3);
        fclose(fp4);
    }

    // TASK 4
    T_eq = 1800; //K
    P_eq = 1 / 1.602177e6; //eV/Å³
    alpha_T = 0.0;
    alpha_P = 0.0;
    tau_T=0.5;
    tau_P = 0.5;
    kappa_T = 160.2177 / 76;
    pressure = 0.0;
    if(task == 4){
        T_eq = T_eq + 200;

        FILE *fp5 = fopen("task_4_eq.csv","w");
        fprintf(fp5, "step,time,temp,pressure,a\n");
        FILE *fp6 = fopen("task_4_prod.csv","w");
        int atoms[] = {0, 50, 100, 150, 200};
        FILE *fp6_xyz = fopen("atoms_task4.extxyz", "w");


        fprintf(fp6, "step,time,temp,pressure,totenergy,prod");
        for (n = 0; n < 5; n++) {
            fprintf(fp6, ",x%d,y%d,z%d", atoms[n], atoms[n], atoms[n]);
        }
        fprintf(fp6, "\n"); 

        lattice_param = 4.03;

        init_fcc(positions , N, lattice_param);
        for(k=0; k<n_atoms; k++){
                for(int l=0; l<dim; l++){
                    delta = 0.065 * lattice_param  * (2.0 * gsl_rng_uniform(r) - 1.0);
                    *(*(positions + k)+l) += delta;
                    *(*(velocities + k)+l) = 0;
                }
        }
        calculate(&potential, &virial, force, positions, N * lattice_param, n_atoms);
    
        double L =  N * lattice_param;
        pressure = (n_atoms * k_B * temperature + virial) / (L*L*L);
        
        simulation_steps = 7500;
        for(i = 0; i<simulation_steps; i++){
            for(n=0; n<n_atoms; n++){
                for(j=0; j<dim; j++){
                    *(*(velocities+n)+j) += 0.5 * dt * *(*(force + n)+j) / m_al;
                    *(*( positions+n)+j) += *(*(velocities + n)+j) * dt;
                }
            }

            calculate(&potential, &virial, force, positions, L, n_atoms);

            total_kinetic_energy = 0.0;

            for(n=0; n<n_atoms; n++){
                for(j=0; j<dim; j++){
                    *(*(velocities+n)+j) += 0.5 *dt * *(*(force + n)+j) / m_al;
                    total_kinetic_energy += *(*(velocities+n)+j) * *(*(velocities+n)+j);
                }
            }

            total_kinetic_energy = total_kinetic_energy * m_al/2;
            temperature = total_kinetic_energy * 2/(n_atoms*k_B*3);
            pressure = (n_atoms * k_B * temperature + virial) / (L*L*L);
            
            if(i == 2500){
                T_eq = 973.15; //K
            }

            alpha_T = 1 + (2*dt/tau_T) * (T_eq - temperature) / temperature;
            alpha_P = 1 - (kappa_T*dt/tau_P) * (P_eq - pressure);


            for(n=0; n<n_atoms; n++){
                for(j=0; j<dim; j++){
                    *(*(velocities+n)+j) = sqrt(alpha_T) * *(*(velocities+n)+j);
                    *(*( positions+n)+j) = cbrt(alpha_P) * *(*( positions+n)+j);
                    }
            }
            L = cbrt(alpha_P) * L;

            fprintf(fp5, "%d,%.6g,%.8g,%.8g,%.8g\n",                     
            i, i*dt, temperature, pressure * 1.602177e6, L / N);
            fprintf(fp6, "%d,%.6g,%.8g,%.8g,%.12g,%d",
            i, i*dt, temperature, pressure * 1.602177e6,
                total_kinetic_energy + potential, 0);
            for (n = 0; n < 5; n++) {
                int p = atoms[n];
                fprintf(fp6, ",%.8g,%.8g,%.8g",
                    positions[p][0], positions[p][1], positions[p][2]);
                }
            fprintf(fp6, "\n");
            write_xyz(fp6_xyz, "Al", positions, velocities, L, n_atoms);

            }
            
        
               
        calculate(&potential, &virial, force, positions, L, n_atoms);
        
        
        simulation_steps = 100000;
        for(i = 0; i<simulation_steps; i++){
            for(n=0; n<n_atoms; n++){
                for(j=0; j<dim; j++){
                    *(*(velocities+n)+j) += 0.5 * dt * *(*(force + n)+j) / m_al;
                    *(*( positions+n)+j) += *(*(velocities + n)+j) * dt;
                }
            }

            calculate(&potential, &virial, force, positions, L, n_atoms);

            total_kinetic_energy = 0.0;

            for(n=0; n<n_atoms; n++){
                for(j=0; j<dim; j++){
                    *(*(velocities+n)+j) += 0.5 *dt * *(*(force + n)+j) / m_al;
                    total_kinetic_energy += *(*(velocities+n)+j) * *(*(velocities+n)+j);
                }
            }

            total_kinetic_energy = total_kinetic_energy * m_al/2;
            temperature = total_kinetic_energy * 2/(n_atoms*k_B*3);
            pressure = (n_atoms * k_B * temperature + virial) / (L*L*L);

            fprintf(fp6, "%d,%.6g,%.8g,%.8g,%.12g,%d",
            i, i*dt, temperature, pressure * 1.602177e6,
                total_kinetic_energy + potential, 1);
            for (n = 0; n < 5; n++) {
                int p = atoms[n];
                fprintf(fp6, ",%.8g,%.8g,%.8g",
                    positions[p][0], positions[p][1], positions[p][2]);
                }
            fprintf(fp6, "\n");
            write_xyz(fp6_xyz, "Al", positions, velocities, L, n_atoms);

            }

        fclose(fp6_xyz);
        fclose(fp5);
        fclose(fp6);
    }

    

    gsl_rng_free (r);
    destroy_2D_array(positions, n_atoms);
    destroy_2D_array(force, n_atoms);
    destroy_2D_array(velocities, n_atoms);
    destroy_2D_array(acceleration, n_atoms);


    return 0;
}
