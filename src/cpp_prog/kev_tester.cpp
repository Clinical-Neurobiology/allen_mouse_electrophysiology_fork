/**************************************************************
Copyright (C) 2012 Kevin Allen
Purpose: test program to do crosscorrelation with fft 
Arguments: 
std::co
Author:Kevin Allen
Date:01.11.2009
***************************************************************/
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <math.h>
#include <unistd.h> // gnu c library
#include <cmath>
#include <fftw3.h>
#include "libelectro.h"
#include "../../config.h"
#include <complex.h>
using namespace std;
int make_wavelet_for_convolution(int sampling_rate,int size,double* data,double frequency);

/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  // parce the arguments from the command line
  int num_arg_needed=0; // required
  int non_opt_arguments; // given by the user
  char *prog_name=argv[0];
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "")) != -1)
    {
      switch (opt)
	{
	default : 
	  {
	    return 1;
	  }
	}
    }
  non_opt_arguments=argc-optind; // number of non-option argument required
  if ((non_opt_arguments) !=  num_arg_needed)
    {
      cerr << '\n';
      cerr << "Usage for " << prog_name << " is \n";
      cerr << prog_name << '\n';
      cerr << "you gave " << non_opt_arguments << " arg and it needs " << num_arg_needed << "\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }

  int fft_size=1024;
  int sampling_rate=20000;
  int m=fft_size/2+1;
  double* signal1;
  double* signal2;
  double* results;
  double* results2;
  fftw_complex *fft_signal1; // complex array return by fft forward
  fftw_complex *fft_signal2;
  fftw_complex *fft_results;
  fftw_plan fft_plan_forward_signal1; // plan to do fft forward
  fftw_plan fft_plan_forward_signal2; // plan to do fft forward
  //  fftw_plan fft_plan_backward_signal1; // plan to do fft backward
  //fftw_plan fft_plan_backward_signal2; // plan to do fft backward
  fftw_plan fft_plan_backward_convolution; // plan to do fft backward
  int i;
  double scale;

  signal1=new double[fft_size];
  signal2=new double[fft_size];
  results=new double[fft_size];
  results2=new double[fft_size];
  fft_signal1=(fftw_complex*) fftw_malloc(sizeof(fftw_complex)*fft_size);
  fft_signal2=(fftw_complex*) fftw_malloc(sizeof(fftw_complex)*fft_size);
  fft_results=(fftw_complex*) fftw_malloc(sizeof(fftw_complex)*fft_size);
  fft_plan_forward_signal1=fftw_plan_dft_r2c_1d(fft_size,signal1,fft_signal1,FFTW_MEASURE);
  fft_plan_forward_signal2=fftw_plan_dft_r2c_1d(fft_size,signal2,fft_signal2,FFTW_MEASURE);
  fft_plan_backward_convolution=fftw_plan_dft_c2r_1d(fft_size,fft_results,results,FFTW_MEASURE);
  fft_plan_backward_convolution=fftw_plan_dft_c2r_1d(fft_size,fft_results,results,FFTW_MEASURE);
  fft_plan_backward_convolution=fftw_plan_dft_c2r_1d(fft_size,fft_results,results,FFTW_MEASURE);

  // make wavelets
  make_wavelet_for_convolution(sampling_rate,fft_size,signal1,200);
  make_wavelet_for_convolution(sampling_rate,fft_size,signal2,200);
  // fft the wavelets
  fftw_execute(fft_plan_forward_signal1);
  fftw_execute(fft_plan_forward_signal2);
  scale=1.0/fft_size;

  for (i=0;i<m;i++) 
    {// pointwise product of the Fourier transforms
      fft_results[i][0]=(fft_signal1[i][0]*fft_signal2[i][0]   -  fft_signal1[i][1]*fft_signal2[i][1])*scale; // A.re * B.re - A.im * B.im
      fft_results[i][1]=(fft_signal1[i][0]*fft_signal2[i][1]  +  fft_signal1[i][1]*fft_signal2[i][0]*scale); // A.re * B.im + A.im * B.re
    }
  fftw_execute(fft_plan_backward_convolution);

  // tested against the Numerical recipes.
  //vector_correlation(signal1,signal2,fft_size,results2);
  
  for (i = 0; i < fft_size;i++)
    {
      cout << signal1[i] << " " << signal2[i] << " " << results[i] <<  " "  << results2[i] << '\n';
    }


  ////////////////// free memory /////////////////////////////
  delete[] signal1;
  delete[] signal2;
  delete[] results;
  delete[] results2;
  fftw_free(fft_signal1);
  fftw_free(fft_signal2);
  fftw_free(fft_results);
  fftw_destroy_plan(fft_plan_forward_signal1);
  fftw_destroy_plan(fft_plan_forward_signal2);
  fftw_destroy_plan(fft_plan_backward_convolution);
  return 0;
}



int make_wavelet_for_convolution(int sampling_rate,int size,double* data,double frequency)
{
  double sd_t;
  double exp_1;
  double exp_2;
  double num_1;
  double den_1;
  double wavelet_standard_deviation_t=1.25; // the largest the number, the wider the wavelet
  double* wavelet;
  sd_t= wavelet_standard_deviation_t/frequency;
  double time_per_bin=(1/(double)sampling_rate);
  double start_time_sec=0-size*time_per_bin/2; 
  double t;
  int i;
  
  if((wavelet=(double*)malloc(sizeof(double)*size))==NULL)
    {
      fprintf(stderr,"problem allocating memory for wavelet in function make_wavelet_for_convolution\n");
      return -1;
    }
  for (i = 0; i < size;i++) 
    {
      t = start_time_sec+i*time_per_bin;
      num_1=pow(t,2);
      den_1=2*pow(sd_t,2);
      exp_1= exp(-(num_1/den_1)); // for the gaussian kernal 
      exp_2= cos(2*M_PI*frequency*t); // sine wave at right frequency
      wavelet[i]=exp_1*exp_2;
    }
  
  // rearrange the wavelet for fast fourier transform
  for (i = 0; i < size/2;i++)
    {
      // place the second half of wavelet at beginning
      data[i]=wavelet[i+size/2];
      // place the first half of the function at the end
      data[i+size/2]=wavelet[i];
    }
  free(wavelet);
  return 0;
}
