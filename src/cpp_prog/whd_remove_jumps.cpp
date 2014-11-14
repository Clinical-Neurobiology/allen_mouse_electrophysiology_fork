/**************************************************************
whd_remove_jumps
Purpose: remove aberent jumps in hd data
std::cout whd file with jumps set at -1
Author:Kevin Allen
Date:22.10.2014
***************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <math.h>
#include <unistd.h> // gnu c library
#include "libelectro.h"
#include "../../config.h"

using namespace std;
/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  // parce the arguments from the command line
  int num_arg_needed=3; // required
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];

  int opt; // to get the option
  // gnu getopt function to get the options 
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
      cerr << "Usage for " << prog_name << " is \n";
      cerr << prog_name
	   << " whd_file res_samples_per_whl_sample res_sampling_rate\n"
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.whd 400 20000" << '\n';
      cerr << "output: x y hd\n\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
	return (1);
    }
  // get the required, non-option arguments
  string whd_file_name = argv[optind];
  int res_samples_per_whl_sample;
  int res_sampling_rate;
  sscanf(argv[optind+1], "%d", &res_samples_per_whl_sample);  
  sscanf(argv[optind+1], "%d", &res_sampling_rate);  

  int* x;
  int* y;
  int* hd; // store the clu no for pairs
  int whd_lines = 0;

  
  ////////////////////////////////////////
  //////////////// read the whd file /////
  ////////////////////////////////////////
  if(! file_length(prog_name,whd_file_name, whd_lines))
    {
      return 1;
    }
  
  x = new double[whd_lines];
  y = new double[whd_lines];
  hd = new double[whd_lines];
  if(! read_three_columns_file(prog_name, whd_file_name, x,y,hd, whl_lines))
    {
      delete[] x;
      delete[] y;
      delete[] hd;
      return 1;
    }


  

  /// identify the jumps







  delete[] x;
  delete[] y;
  delete[] hd;
  return 0;
}
