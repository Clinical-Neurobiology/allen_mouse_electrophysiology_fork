/****************************************************************************
Copyright (C) 2012 Kevin Allen
event_manip
Purpose: interpolate a power spectrum to have a value every 5 Hz
         
Arguments : power_spectrum_file  min_freq interval max_freq

Compile:g++ -Wall -g -o interpolate_ps.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:05.11.2010
****************************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <math.h>
#include "libelectro.h"
#include "../../config.h"



using namespace std;

/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  string prog_name=argv[0];
  int num_arg_needed=4;
  int non_opt_arguments; // given by the user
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
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr << argv[0] << " takes 4 arguments\n" 
	   <<"power_spectum_file minimum_freq inter_freq_interval max_freq\n";
      cerr << "here is an example\n";
      cerr << argv[0] << " power_spectrum_file 0 5 100" << '\n';
      cerr << "you gave " << non_opt_arguments << " arguments\n";
      return (1);
    }
  
  string file_1_name = argv[optind];
  double min_freq;
  double inter_freq;
  double max_freq;
  sscanf(argv[optind+1], "%lf", &min_freq);
  sscanf(argv[optind+2], "%lf", &inter_freq);
  sscanf(argv[optind+3], "%lf", &max_freq);
  
  double* ps_freq;
  double* ps_power;
  int file_1_lines;

 // read one file 
  if(! file_length(prog_name,file_1_name,file_1_lines))
    {
      return 1;
    }
  ps_freq= new double[file_1_lines];
  ps_power= new double[file_1_lines];
  if(! read_two_columns_file(prog_name, file_1_name, ps_freq, ps_power))
    {
      delete[] ps_freq;
      delete[] ps_power;
      return 1;
    }



  delete[] ps_freq;
  delete[] ps_power;
  return (0);
}
