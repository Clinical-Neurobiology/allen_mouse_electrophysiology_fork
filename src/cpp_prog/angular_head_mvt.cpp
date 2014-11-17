/****************************************************************************
Copyright (C) 2014 Kevin Allen
angular_head_mvt.cpp
Purpose: analyze angular head mvt

Author:Kevin Allen
Date:17.11.2014
****************************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <math.h>
#include <unistd.h>
#include "libelectro.h"
#include "../../config.h"
using namespace std;

/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  bool with_s_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=4;
  int non_opt_arguments; // given by the user
  double smooth_hd=0;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "s:")) != -1)
    {
      switch (opt)
	{
	case  's':
	  {
	    with_s_opt=true;
	    smooth_hd=atof(optarg);
	    break;
	  }
	default : 
	  {
	    return 1;
	  }
	}
    }
  non_opt_arguments=argc-optind; // number of non-option argument required
  if ((non_opt_arguments) !=  num_arg_needed)
    {
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr << prog_name << ", detect certain angular head mvt in the whd file\n";
      cerr 	<< prog_name << " takes 5 arguments\n" 
		<<"whd_file px_per_cm res_sampling_rate res_sampling_rate_hz [-s <smoothing_hd>]\n" ;
      cerr << "example:" << prog_name << " ls97-07052014-0107.whd 10 20000 400" << "\n\n";
      cerr << "Option -s: to smooth the head direction, give the standard deviation of smoothing kernel (in whl samples)\n";
      cerr << "you gave: \n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << i << " " << argv[i] << '\n';
	}
      return (1);
    }
  string whd_file_name;
  double px_per_cm;
  int res_sampling_rate;
  int res_samples_per_whl_sample;
  double* x=NULL;
  double* y=NULL;
  double* hd=NULL;
  double* hd_lin=NULL;
    
  int whd_lines;
  int look_back_max =4; // for linear_speed in whl file
  int look_ahead_max =4; // for linear_speed in whl file
      

  // read arguments
  whd_file_name =  argv[optind];
  sscanf(argv[optind+1], "%lf", &px_per_cm);
  sscanf(argv[optind+2], "%d", &res_sampling_rate);
  sscanf(argv[optind+3], "%d", &res_samples_per_whl_sample);
  
  if (res_samples_per_whl_sample < 0)
    {
      cerr << prog_name << ": res_samples_per_whl_sample is smaller than 0\n";
      cerr << "res_samples_per_whl_sample: " << res_samples_per_whl_sample << "\n";
      return 1;
    }
 
 if (res_sampling_rate < 0)
    {
      cerr << prog_name << ": res_sampling_rate is smaller than 0\n";
      cerr << "res_sampling_rate: " << res_sampling_rate << "\n";
      return 1;
    }
 
 // read whd file 
 if(! file_length(prog_name,whd_file_name,whd_lines))
   {
     return 1;
   }
 x = new double[whd_lines];
 y = new double[whd_lines];
 hd = new double [whd_lines];
 
 if(! read_three_columns_file(prog_name, whd_file_name, x, y,hd, whd_lines))
   {
     delete[] x;
     delete[] y;
     delete[] hd;
     return 1;
   }
 if(with_s_opt)
   { // smooth hd array
     smooth_double_gaussian_circular(prog_name,hd,whd_lines, smooth_hd, -1.0);
   }
 
 hd_lin = new double[whd_lines];
 linearize_circular_data(hd,hd_lin,whd_lines,-1.0);

 


 delete[] x;
 delete[] y;
 delete[] hd;
 delete[] hd_lin;
 return (0);
}
