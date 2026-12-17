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

double gradPsiT(double *R, int dim, double alpha){
    double grad_psi = 0.0;
    double r1[3] = {R[0], R[1], R[2]};
    double r2[3] = {R[3], R[4], R[5]};
    double Lr12 = distance_between_vectors(r1,r2, dim);

    grad_psi = - 0.5 * (Lr12*Lr12) / ((1+alpha*Lr12)*(1+alpha*Lr12));
    return grad_psi;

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

void init_R(double *R, double *Rp,gsl_rng *  r){
        R[0] = (1.0 - 2.0 * gsl_rng_uniform(r));
        R[1] = (1.0 - 2.0 * gsl_rng_uniform(r));
        R[2] = (1.0 - 2.0 * gsl_rng_uniform(r));
        R[3] = (1.0 - 2.0 * gsl_rng_uniform(r));
        R[4] = (1.0 - 2.0 * gsl_rng_uniform(r));
        R[5] = (1.0 - 2.0 * gsl_rng_uniform(r));
        set(Rp,R);
}

double calc_gamma(int p, double beta){
    return pow(p, -beta);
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
    double d = 1.5;
    int metropolis_steps = 1000000;

    int task = 2;
    
    int repititions = 1;
    int tot_alpa_steps = 0;
    int tot_beta_steps = 0;
    double alpha_delta = 0.0;
    double beta_delta = 0.0;
    double beta = 0.0;
    double gamma_p = 0.0;

    double R[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double Rp[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    FILE * fp = NULL;
    if(task == 1){

        R[0] = 1.0;
        Rp[0] = 1.0;
        R[3] = -1.0;
        Rp[3] = -1.0;

        fp = fopen("Data/metropolisMC.csv","w");
        fprintf(fp, "step,accepted,r1,r2,r3,r4,r5,r6,theta,x,EL\n");

    }else if(task == 2){
        R[0] = 10.0;
        Rp[0] = 10.0;
        R[3] = -10.0;
        Rp[3] = -10.0;
        fp = fopen("Data/metropolisMC_2.csv","w");
        fprintf(fp, "step,accepted,r1,r2,r3,r4,r5,r6,theta,x,EL\n");

    }else if(task == 3){
        
        fp = fopen("Data/metropolisMC_3.csv","w");
        fprintf(fp, "step,accepted,EL_mean,EL_var,alpha,rep\n");

        alpha = 0.075;
        repititions = 5;
        metropolis_steps = 20000000;
        tot_alpa_steps = 15;
        alpha_delta = (0.225 - 0.075)/ (double)tot_alpa_steps;


    }else if(task == 4){
        
        fp = fopen("Data/metropolisMC_4.csv","w");
        fprintf(fp, "step,accepted,EL_mean,EL_var,alpha,beta,GradE\n");

        alpha = 0.075;
        beta = 0.5;
        repititions = 1;
        tot_alpa_steps = 100;
        tot_beta_steps = 5;
        alpha_delta = (0.225 - 0.075)/ (double)tot_alpa_steps;
        beta_delta = (1-0.5) /  (double)tot_beta_steps;


    }else if(task == 5){
        
       
        alpha = 0.1435;
        repititions = 5;
        metropolis_steps = (int)(140000000.0 / (double)repititions);
        
    }




    if (task != 5 && fp == NULL ) {
        perror("error.csv");
        return 1;
    }

    int Neq = 1500;
    double prob_Psi_n, prob_Psi_m = 0.0;
    int dim = 3;
    double w = 0.0;
    int step, alpha_step, rep, beta_step = 0;
    double theta, x = 0.0;
    double accept_n = 0.0;
    int accepted = 0;
    double EL_mean = 0.0;
    double EL_var = 0.0;
    double EL_local = 0.0;
    double Exp_EL_2 = 0.0;
    double Exp_EL2_ = 0.0;
    
    double gradPsi = 0.0;
    double E_gradPsi = 0.0;
    double E_EL_gradPsi = 0.0;
    double gradE = 0.0;
    char fname[100];

    for(beta_step = 0; beta_step < tot_beta_steps + 1;beta_step++){
    for(alpha_step = 0; alpha_step < tot_alpa_steps + 1; alpha_step++){
        for(rep = 0; rep < repititions; rep++){
            if(task >= 3){
                init_R(R, Rp, r);
            }

            if(task == 5){
                snprintf(fname, sizeof fname, "Data/metropolisMC_5rep_%d.csv", rep);
                fp = fopen(fname, "w");
                if (fp == NULL) { perror(fname); return 1; }
                fprintf(fp, "step,EL\n");

            }
            
            EL_mean = 0.0;
            EL_var = 0.0;
            EL_local = 0.0;
            Exp_EL_2 = 0.0;
            Exp_EL2_ = 0.0;
            accepted = 0;

            E_gradPsi = 0.0;
            E_EL_gradPsi = 0.0;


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
                if(task < 3){
                    x = cal_correlation(R, dim);
                    theta = acos(x);
                }
                EL_local = EL(R, dim, alpha);
                
                if(task < 3){
                    
                    fprintf(fp, "%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", step, accepted, R[0], R[1], R[2], R[3], R[4], R[5], theta, x, EL_local);
                }

                if(task >= 3 && step >= Neq){
                    Exp_EL2_ += pow(EL_local, 2);
                    Exp_EL_2 += EL_local;
                }

                if(task == 4 && step >= Neq){
                    gradPsi = gradPsiT(R, dim, alpha);
                    E_gradPsi += gradPsi;
                    E_EL_gradPsi +=  EL_local * gradPsi;

                }

                if(task == 5 && step >= Neq){
                    fprintf(fp, "%d,%.17g\n", step, EL_local);

                }

            }
            EL_mean = Exp_EL_2 / (double)(metropolis_steps-Neq);
            EL_var = Exp_EL2_/(double)(metropolis_steps-Neq) - pow(EL_mean, 2);
            printf("task %d | rep %d | alpha %.4f | d %.2f | acc %.3f | EL_mean %.6f | EL_var %.4f\n", task, rep, alpha, d, accepted / (double) metropolis_steps, EL_mean, EL_var);

            if(task == 4){
                E_gradPsi = E_gradPsi / (double)(metropolis_steps-Neq);
                E_EL_gradPsi = E_EL_gradPsi / (double)(metropolis_steps-Neq);
                gradE = 2*(E_EL_gradPsi - EL_mean * E_gradPsi);

                fprintf(fp, "%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g\n", step, accepted, EL_mean, EL_var, alpha, beta, gradE);

            }

            if(task == 3){
                fprintf(fp, "%d,%d,%.17g,%.17g,%.17g,%d\n", step, accepted, EL_mean, EL_var, alpha, rep);
            }

            if(task == 5){
                     fclose(fp);
            }

        }
        if(task == 3){

            alpha += alpha_delta;
        }else if(task == 4){
            gamma_p = calc_gamma(alpha_step+1, beta);
            alpha -= gamma_p * gradE;
        }

    }
    if(task == 4){
        beta += beta_delta;
        alpha = 0.075;
    }
    }
    if(task < 5){
        fclose(fp);
    }
    gsl_rng_free(r);

    return 0;
}
