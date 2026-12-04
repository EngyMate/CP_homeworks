#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <gsl/gsl_fft_real.h>
#include <gsl/gsl_fft_halfcomplex.h>
#include <complex.h>

#include "tools.h"

void
elementwise_addition(
                     double *res,
                     double *v1,
                     double *v2,
                     unsigned int len
                    )
{
	int i = 0;
	for(i=0;i < len; i++)
	{
		*(res+i) = *(v1+i) + *(v2 + i);
	}
}

void
elementwise_multiplication(
                           double *res,
                           double *v1,
                           double *v2,
                           unsigned int len
                          )
{
	int i = 0;
	for(i=0;i < len; i++)
	{
		*(res+i) = *(v1+i) * *(v2 + i);
	}
}

void
addition_with_constant(
                       double *res,
                       double *v,
                       double constant,
                       unsigned int len)
{
	int i = 0;
	for(i=0;i < len; i++)
	{
		*(res+i) = *(v+i) + constant;
	}

}

void
multiplication_with_constant(
                             double *res,
                             double *v,
                             double constant,
                             unsigned int len)
{
	int i = 0;
	for(i=0;i < len; i++)
	{
		*(res+i) = *(v+i) * constant;
	}

}

double
dot_product(
            double *v1,
            double *v2,
            unsigned int len
           )
{
    	if(v1 == NULL) return 0.0;
	if(v2 == NULL) return 0.0;

	int i = 0;
	double sum = 0.0;
	for(i=0;i < len; i++)
	{
		sum += *(v1+i) * *(v2+i) ;
	}
	return sum;
}

double **
create_2D_array(
                unsigned int row_size,
                unsigned int column_size
               )
{
	double **array = malloc(row_size * sizeof(double *));
	if(array == NULL) return NULL;

	double *data = calloc((size_t)row_size * column_size, sizeof(double));
	if(data == NULL){
        	free(array);
        	return NULL;
	}

	for(unsigned int i = 0; i < row_size; i++){
		array[i] = data + (size_t)i * column_size;
	}
	return array;
}

void
destroy_2D_array(
                 double **array,
                 unsigned int n
                )

{
	if(array == NULL) return;
	free(array[0]);
	free(array); 
}

void
matrix_vector_multiplication(
                             double *result,
                             double **A,
                             double *b,
                             unsigned int n,
                             unsigned int m
                            )
{
    	if(result == NULL) return;
	if(A == NULL) return;
	if(b == NULL) return;

	int i = 0;
	int j = 0;

	double sum = 0.0;
	for(i=0;i < n; i++)
	{
		sum = 0.0;
		double * row =*(A+i);
		for(j=0;j < m; j++)
		{
			sum += *(row+j) * *(b+j) ;
		}
		*(result+i)=sum;
	}

}

void
matrix_matrix_multiplication(
                             double **result,
                             double **A,
                             double **B,
                             unsigned int n,
                             unsigned int m,
                             unsigned int k
                            )
{
	if(result == NULL) return;
	if(A == NULL) return;
	if(B == NULL) return;

	int i = 0;
	int j = 0;
	int l = 0;
	double sum = 0.0;

	for(i=0;i < n; i++)
	{
		double * A_row =*(A+i);
      		double * r_row =*(result+i);

		for(l=0;l < k; l++)
		{

			sum = 0.0;
			for(j=0;j < m; j++)
			{
				sum += *(A_row+j) * *(*(B+j)+l);
			}
			*(r_row+l) = sum;
		}

	}
}

double
vector_norm(
            double *v1,
            unsigned int len
           )
{
    
	double sum = 0.0;
	for (int i=0; i<len; i++){
		sum += pow(*(v1+i), 2.0);
	}
	return sqrt(sum);
}


void
normalize_vector(
                 double *v1,
                 unsigned int len
                )
{
	double norm = 1/vector_norm(v1, len);
	multiplication_with_constant(v1, v1, norm, len);
}

double
average(
        double *v1,
        unsigned int len
       )
{
	double sum = 0.0;
	for(int i=0; i<len; i++){
		sum += *(v1 + i);
	}

	return sum / len;
}


double
standard_deviation(
                       double *v1,
                       unsigned int len
                  )
{
	double avg = average(v1, len);
	double std = 0.0;
	for(int i = 0; i<len; i++){
		std += pow(*(v1+i) - avg, 2.0);

	}
    return sqrt(std / len);
}

double
distance_between_vectors(
                         double *v1,
                         double *v2,
                         unsigned int len
                        )
{
    	double sum = 0.0;
	for(int i=0; i<len; i++){
		sum += pow(*(v1+i) - *(v2+i), 2.0);
	}
	return sqrt(sum);
}

void
cumulative_integration(
                       double *res,
                       double *v,
                       double dx,
                       unsigned int v_len
                      )
{
	*res = 0;
	for(int i = 1; i<v_len; i++){
		*(res + i) = *(res + i - 1) + 0.5 * (*(v + i - 1) + *(v + i)) * dx;
	} 
}


void
write_xyz(
          FILE *fp,
          char *symbol,
          double **positions,
          double **velocities,
          double alat,
          int natoms)
{
    fprintf(fp, "%i\nLattice=\"%f 0.0 0.0 0.0 %f 0.0 0.0 0.0 %f\" ", natoms, alat, alat, alat);
    fprintf(fp, "Properties=species:S:1:pos:R:3:vel:R:3 pbc=\"T T T\"\n");
    for(int i = 0; i < natoms; ++i){
        fprintf(fp, "%s %f %f %f %f %f %f\n", symbol,
                positions[i][0], positions[i][1], positions[i][2],
                velocities[i][0], velocities[i][1], velocities[i][2]);
    }
}

void fft_freq(
          double *res,
              int n,
              double timestep)
{

}

/* Freely given functions */
void
skip_line(FILE *fp)
{
    int c;
    while (c = fgetc(fp), c != '\n' && c != EOF);
}

void
read_xyz(
         FILE *fp,
         char *symbol,
         double **positions,
         double **velocities,
         double *alat)
{
    int natoms;
    if(fscanf(fp, "%i\nLattice=\"%lf 0.0 0.0 0.0 %lf 0.0 0.0 0.0 %lf\" ", &natoms, alat, alat, alat) == 0){
        perror("Error");
    }
    skip_line(fp);
    for(int i = 0; i < natoms; ++i){
        if(fscanf(fp, "%s %lf %lf %lf ",
                  symbol, &positions[i][0], &positions[i][1], &positions[i][2]) != 4 ||
           fscanf(fp, "%lf %lf %lf\n",
                  &velocities[i][0], &velocities[i][1], &velocities[i][2]) != 3){
            fprintf(stderr, "Error: failed to read atom %d from xyz file\n", i);
            return;
        }
    }
}

void powerspectrum(
           double *res,
           double *signal,
           int n,
                   double timestep)
{
    /* Declaration of variables */
    double *complex_coefficient = malloc(sizeof(double) * 2*n); // array for the complex fft data
    double *data_cp = malloc(sizeof(double) * n);

    /*make copy of data to avoid messing with data in the transform*/
    for (int i = 0; i < n; i++) {
    data_cp[i] = signal[i];
    }

    /* Declare wavetable and workspace for fft */
    gsl_fft_real_wavetable *real;
    gsl_fft_real_workspace *work;

    /* Allocate space for wavetable and workspace for fft */
    work = gsl_fft_real_workspace_alloc(n);
    real = gsl_fft_real_wavetable_alloc(n);

    /* Do the fft*/
    gsl_fft_real_transform(data_cp, 1, n, real, work);

    /* Unpack the output into array with alternating real and imaginary part */
    gsl_fft_halfcomplex_unpack(data_cp, complex_coefficient,1,n);

    /*fill the output powspec_data with the powerspectrum */
    for (int i = 0; i < n; i++) {
    res[i] = (complex_coefficient[2*i]*complex_coefficient[2*i]+complex_coefficient[2*i+1]*complex_coefficient[2*i+1]);
    res[i] *= timestep / n;
    }

    /* Free memory of wavetable and workspace */
    gsl_fft_real_wavetable_free(real);
    gsl_fft_real_workspace_free(work);
    free(complex_coefficient);
    free(data_cp);
}
