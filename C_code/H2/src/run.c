#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "tools.h"
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <time.h>

double PsiT(double *R, int dim, double alpha) {
    double phi = 0.0;
    double r1[3] = {R[0], R[1], R[2]};
    double r2[3] = {R[3], R[4], R[5]};

    double Lr1 = vector_norm(r1, dim);
    double Lr2 = vector_norm(r2, dim);
    double Lr12 = distance_between_vectors(r1,r2, dim);

    phi = exp(-2 * Lr1)*exp(-2 * Lr2)*exp(Lr12 /(2 * (1 + alpha * Lr12)));
    return phi;
}

double EL(double *R, int dim, double alpha){
    double _EL = 0.0;
    
    double r1[3] = {R[0], R[1], R[2]};
    double r2[3] = {R[3], R[4], R[5]};

    double hat_r1[3]={0.0, 0.0, 0.0};
    double hat_r2[3]={0.0, 0.0, 0.0};
    
    addition_with_constant(hat_r1, r1, 0.0, dim);
    addition_with_constant(hat_r2, r2, 0.0, dim);
    normalize_vector(hat_r1, dim);
    normalize_vector(hat_r2, dim);

    double Lr12 = distance_between_vectors(r1,r2, dim);
    
    double res1[3]={0.0, 0.0, 0.0};
    double res2[3]={0.0, 0.0, 0.0};
    
    multiplication_with_constant(res1, hat_r2, -1, dim);
    elementwise_addition(res1, hat_r1, res1, dim);
    
    multiplication_with_constant(res2, r2, -1, dim);
    elementwise_addition(res2, r1, res2, dim);

    double dot_term = dot_product(res1, res2, dim);

    _EL = -4 +  dot_term / (Lr12 * pow(1+ alpha*Lr12, 2)) - 1/ (Lr12*pow(1+alpha*Lr12,3)) - 1/(4*pow(1+alpha*Lr12,4)) + 1/Lr12;

    return _EL;
}

double cal_correlation(double *R, int dim){

    double r1[3] = {R[0], R[1], R[2]};
    double r2[3] = {R[3], R[4], R[5]};
    
    double x = dot_product(r1, r2, dim);
    x = x / (vector_norm(r1,dim)*vector_norm(r2,dim));
    return x;
}

void set(double *R, double *Rp){
            R[0] = Rp[0];
            R[1] = Rp[1];
            R[2] = Rp[2];
            R[3] = Rp[3];
            R[4] = Rp[4];
            R[5] = Rp[5];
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

    
    double alpha = 0.1;
    double d = 0.5;
    int metropolis_steps = 1000000;

    int task = 2;


    double R[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double Rp[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    FILE * fp;
    if(task == 1){

        R[0] = 1.0;
        Rp[0] = 1.0;
        R[3] = -1.0;
        Rp[3] = -1.0;

        fp = fopen("Data/metropolisMC.csv","w");
        fprintf(fp, "step,accepted,r1,r2,r3,r4,r5,r6,theta,x,EL\n");

    }else if(task == 2){

        fp = fopen("Data/metropolisMC_2.csv","w");
        fprintf(fp, "step,accepted,r1,r2,r3,r4,r5,r6,theta,x,EL\n");

    }


    if (fp == NULL) {
        perror("error.csv");
        return 1;
    }


    double prob_Psi_n, prob_Psi_m = 0.0;
    int dim = 3;
    double w = 0.0;
    int step = 0;
    double theta, x = 0.0;
    double accept_n = 0.0;
    int accepted = 0;
    double El = 0.0;

    prob_Psi_m = pow(PsiT(R, dim, alpha), 2);

    for(step = 0; step < metropolis_steps; step++){
        int prop_n = (int) ( 6.0 * gsl_rng_uniform(r));
        
        Rp[prop_n] += d * (1.0 - 2.0 * gsl_rng_uniform(r));
        
        prob_Psi_n = pow(PsiT(Rp, dim, alpha), 2);

        w =  prob_Psi_n / prob_Psi_m; 

        accept_n = fmin(1.0, w);
    
        if(accept_n == 1.0){
            set(R, Rp);
            prob_Psi_m = prob_Psi_n;
            accepted++;
        }else{
            if(gsl_rng_uniform(r) < accept_n){
                set(R, Rp);
                prob_Psi_m = prob_Psi_n;
                accepted++;
            }else{
                set(Rp, R);
            }
        }
        
        x = cal_correlation(R, dim);
        theta = acos(x);
        El = EL(R, dim, alpha);

        fprintf(fp, "%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", step, accepted, R[0], R[1], R[2], R[3], R[4], R[5], theta, x, El);

    }
    fclose(fp);
    gsl_rng_free(r);

    return 0;
}
