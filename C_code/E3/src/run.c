#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <time.h>

#define PI 3.141592653589

typedef struct {
    double position;
    double velocity; 
} result_t;


/*
 * The following struct is defined in the header file
 * Use it to store the result

 */


/* **********************************************
 *
 * Perform one step of the BD3 algorithm and
 * store the positions and velocities in result
 *
 * Parameters
 * ----------
 *  initial_position  - the initial position of the 
 *                      particle
 *  initial_veclotity - the initial velocity of the 
 *                      particle
 *  w0                - the angular frequency of the
 *                      optical trap
 *  dt                - the timestep
 *  eta               - 1 / relaxation time
 *  kB                - Boltzmann constant
 *  mass              - mass of particle
 *  T                 - The temperature
 *  k                 - GSL random number generator object
 *
 * Returns
 * -------
 *  Struct with the result
 *
 * **********************************************/
result_t BD3(double initial_position, double initial_velocity, double w0, double dt, double eta, double kB, double mass, double T, gsl_rng *k)
{
    result_t result;
    result.position = initial_position;
    result.velocity = initial_velocity;
    double c0 = exp(-eta * dt);
    double sqrt_c0 = sqrt(c0);
    double sqrt_invc0 = sqrt(1 - c0);
    double thermal_v = sqrt(kB*T / mass);

    double force = -1 * (mass * w0 * w0) * result.position;
    double acc = force / mass;

    result.velocity = 0.5 * acc * dt + sqrt_c0 * result.velocity + thermal_v*sqrt_invc0 * gsl_ran_gaussian(k, 1.0);
    result.position = result.position + result.velocity*dt;

    force = -1 * (mass * w0 * w0) * result.position;
    acc = force / mass;

    result.velocity = 0.5 * sqrt_c0 * acc*dt +sqrt_c0*result.velocity + thermal_v * sqrt_invc0 * gsl_ran_gaussian(k, 1.0);

    return result;
}

int
run(
    int argc,
    char *argv[]
   )
{
    
    const gsl_rng_type * T;
    gsl_rng * r;
    gsl_rng_env_setup();
    T = gsl_rng_default;
    r = gsl_rng_alloc(T);
    time_t seed = time(NULL);
    gsl_rng_set(r, seed);
    
    double sigma_0 = 1.0;

    result_t init_state;
    init_state.position = gsl_ran_gaussian(r, sigma_0);
    init_state.velocity = gsl_ran_gaussian(r, sigma_0);

    result_t trajectories[4] = {init_state, init_state ,init_state, init_state};
    
    int task = 1;
    
    FILE * fp = NULL;
    if(task == 1){

        fp = fopen("Data/brownian_task4.csv","w");
        fprintf(fp, "step,x1,x2,x3,x4,v1,v2,v3,v4\n");

    }
    
    int iter,reps = 0;
    int sim_steps = 2000000;
    double w0= 3.1 * PI * 2;
    double kB = 1.380649 * pow(10, -8);
    double rho =  2.65 * pow(10, -6);
    double d = 2.79;
    double sphere_volume = (4.0/3.0)*PI* pow(d/2, 3);
    double mass = sphere_volume * rho;
    double Temp = 297.0;

    
    double dt_arr[4] = {0.005, 0.005, 0.001, 0.001};
    double eta_arr[4] = {1/0.1473, 1/0.0485, 1/0.1473, 1/0.0485};

    for(iter = 0; iter < sim_steps; iter++){
        fprintf(fp, "%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", iter ,trajectories[0].position,  trajectories[1].position, trajectories[2].position, trajectories[3].position, trajectories[0].velocity, trajectories[1].velocity, trajectories[2].velocity, trajectories[3].velocity);
        for(reps = 0; reps < 4; reps++){
                trajectories[reps] = BD3(trajectories[reps].position , trajectories[reps].velocity, w0, dt_arr[reps], eta_arr[reps], kB, mass, Temp, r);
        }
    }

    fclose(fp);

    // Write your code here
    // This makes it possible to test
    // 100% of you code
    return 0;
}
