/****************************************************************************
Copyright (C) 2010 Kevin Allen
Program to get the power of an oscillation in time windows for
one channel of a binary file

Steps : 1) fourier transform
        2) bandpass filter
        3) inverse fourier transform
        4) calculate the power (root mean square) and print

Comes for Chapter 12 of Numerical Recipes in C++ pages 618-620, 3rd ed.
Read one channel from data file, fft, filter out some frequencies, -1fft, print
This assumes that twice the size of the data from one channel can be stored in memory
Arguments:	1) file name
	    	2) number of channels
		3) channel of interest
                4) sampling_rate
                5) lower limit of filter in Hz
                6) higher limit of filter in Hz
                7) size of time window (in data point) for power detection

Options: -r <ref_chan> -s <steps_between_windows>
compile:g++ -Wall -g -o oscillation_power oscillation_power.cpp ../../lib/libelectro.h
****************************************************************************/
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <unistd.h> // gnu c library
#include <math.h>
#include "libelectro.h"
#include "../../config.h" // code to read data file

using namespace std;
/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  char *prog_name = argv[0];
  bool with_r_opt= false;
  bool with_s_opt= false;
  bool with_m_opt= false;
  int num_arg_needed=7;
  int non_opt_arguments; // given by the user
  int ref_channel=0;
  int window_step=0;
  int m=32768; //for fast fourier transform (size of segment/2)
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "m:r:s:")) != -1)
    {
      switch (opt)
        {
	case  'r':
          {
            with_r_opt=true;
            ref_channel=atoi(optarg);
            break;
          }
	case  's':
          {
            with_s_opt=true;
            window_step=atoi(optarg);
            break;
          }
	case  'm':
          {
            with_m_opt=true;
            m=atoi(optarg);
            break;
          }

	default : 
          {
            return 1;
          }
	}
    }
  non_opt_arguments=argc-optind; // number of non-option argument required
  if (non_opt_arguments != num_arg_needed)
    {
      cerr << '\n';
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr 	<< argv[0] << " takes 8 args" 
		<<" (prog_name file_name num_channels channel_of_interest sampling_rate lower_limit_filter higher_limit_filter window_size_for_power_res)" << '\n';
      cerr << "Here is an example: prog_name jc24-1404-0405.dat 64 2 20000 30 80 2000" << '\n';

      cerr << "Channels of interest is from 0 to number_channels-1\n"
	   << "Sampling_rate is in Hz\n"
	   << "Limits for band pass filtering are in Hz\n"
	   << "Window_size is in data point (res)\n";
      cerr << "Option -r: give the reference channel, the ref channel is substracted before filtering and power calc\n";
      cerr << "Option -s: give the steps between windows, in res value\n";
      cerr << "Option -m, set value of m, should be pow 2, data segments will have size of 2M, output will have M+1 number of frequencies (see page 652 Numerical Recipies 3rd)\n";
      cerr << "The output is the root mean square for each window\n";
      cerr << "possible values for m: \n";
      for (int i = 10; i < 18; i++)
	{
	  cerr << (int)pow((double)2,(double)i) << '\n';
	}	
      cerr << "you gave " << non_opt_arguments << " arg:\n";
      cerr << "what was given\n" ;
      for (int i = 0; i < argc; i++)
	{
	  cerr << "argv " << i << ":" <<  argv[i] << '\n';
	}

      return (1);
    }
  // window size for the block of data to fft, needs to be a pow of 2
  short* file_data;
  short* ref_data;
  int num_channels; // number of channels in file
  int channel_to_scan; // channels of interest
  int sampling_rate; 
  int total_samples;

  int window_size; // for power calculation
  int num_windows; // for power calculation
  int start_index;
  int end_index;
  double sum_square;
  double mean_square;
  double root_mean_square;
  
  
  int lower_limit_filter;
  int higher_limit_filter;
 
  char *file_name = argv[optind];
  sscanf(argv[optind+1],"%d",&num_channels);
  sscanf(argv[optind+2],"%d",&channel_to_scan);
  sscanf(argv[optind+3],"%d",&sampling_rate);
  sscanf(argv[optind+4],"%d",&lower_limit_filter);
  sscanf(argv[optind+5],"%d",&higher_limit_filter);
  sscanf(argv[optind+6],"%d",&window_size);
  
  if (with_s_opt==false)
    {
      window_step=window_size;
    }
  
  ///////////////////////////////////////////////////////////////
 // do some check for arguments
 ///////////////////////////////////////////////////////////////
  if (channel_to_scan < 0 || channel_to_scan > num_channels -1)
    {
      cerr << prog_name << ": channel_to_scan should be between 0 and " << num_channels-1 << "\n";
      return 1;
    }
  if (sampling_rate < 0)
    {
      cerr << prog_name << ": sampling rate should be larger than 0\n";
      return 1;
    }
  if (lower_limit_filter < 0 || lower_limit_filter > sampling_rate/2)
    {
      cerr << prog_name <<": lower_limit_filter should be between 0 and " << sampling_rate/2 << "\n";
      return 1;
    }
  
  if (higher_limit_filter < lower_limit_filter || higher_limit_filter > sampling_rate/2)
    {
      cerr << prog_name <<": higher_limit_filter should be between " << lower_limit_filter << " and " << sampling_rate/2 << "\n";
      return 1;
    }
  
  if (window_size <= 0)
    {
      cerr << prog_name << ": window size should be larger than 0 in " <<'\n';
      return 1;
    }
  if (ref_channel < 0 || ref_channel > num_channels-1)
    {
      cerr << prog_name << ": reference channel should be from 0 to " << num_channels-1 <<'\n';
      
    }
  if ( window_step <= 0)
    {
      cerr << prog_name << ": window_step should be larger than 0 in " <<'\n';
      return 1;
    }
  if (!(((m | (m - 1)) + 1) / 2 == m))
    {
      cerr << prog_name << " m should be a power of 2\n";
      cerr << "try...\n";
      for (int i = 10; i < 18; i++)
	{
	  cerr << (int)pow((double)2,(double)i) << '\n';
	}	
      cerr << "for example\n";
      return 1; 
    }

  
  ////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////////
  struct data_file_si df; // create the structure for file
  if(init_data_file_si(&df,file_name,num_channels)!=0) // initialize
    {
      cerr << prog_name << ": problem initialisation of file " << file_name << '\n';
      return 1;
    }
  // get the number of samples for the entire file
  total_samples=df.num_samples_in_file;
  
  // arrays to read the file
  file_data = new short [total_samples];
  
  // read the entire channel

  if(data_file_si_get_data_one_channel(&df,channel_to_scan,file_data,0,total_samples)!=0)
    {
      cerr << prog_name << ": problem getting data from " << file_name << "\n";
      return 1;
    }
  
  band_pass_filter_one_channel_fftw(prog_name,file_data, total_samples,m,sampling_rate,lower_limit_filter,higher_limit_filter);
    
  if (with_r_opt==true) // substract a reference channel if needed
    {
      ref_data = new short [total_samples];
      if(data_file_si_get_data_one_channel(&df,ref_channel,ref_data,0,total_samples)!=0)
	{
	  cerr << prog_name << ": problem getting data from " << file_name << "\n";
	  return 1;
	}
       band_pass_filter_one_channel_fftw(prog_name,ref_data, total_samples,m,sampling_rate,lower_limit_filter,higher_limit_filter);
       for (int i = 0; i < total_samples; i++)
	{
	  file_data[i]=file_data[i]-ref_data[i];
	}
      delete[] ref_data;
    }
  
  // calculate the root_mean_square of the signal for windows
  num_windows=total_samples/window_step;
  for (int i = 0; i < num_windows; i++)
    {
      start_index=i*window_step;
      end_index=(i*window_step)+window_size;
      sum_square = 0;
      for (int j = start_index; j < end_index; j++)
	{
	  sum_square=sum_square+(file_data[j]*file_data[j]);
	}
      mean_square=sum_square/window_size;
      root_mean_square=sqrt(mean_square);
      cout << start_index << " " << end_index << " " << root_mean_square <<'\n';
    }
  // delete memory
  delete [] file_data; 
  return 0; 
}
