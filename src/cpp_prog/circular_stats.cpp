/**************************************************************
circular_stats
Purpose: stats for circular data
Standard Output n mean_direction standard_deviation mean_vector_length rayleigh_p
Compile:g++ -Wall -g -o circular_stats circular_stats.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:03.04.2009
***************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <unistd.h> // gnu c library
#include <math.h>
#include "libelectro.h"
#include "../../config.h"


using namespace std;

/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  string prog_name=argv[0];
  // flags for options
  // variables necessary to get the option argument
  int num_arg_needed=1;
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
  if ((non_opt_arguments) !=  num_arg_needed && non_opt_arguments != 0)
    {
      cerr << '\n';
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr << "Usage for " << prog_name << " is \n";
      cerr << prog_name<< " file\n" << "or\n" << "cat file | " << prog_name << '\n';
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.degree" << '\n';
      cerr << '\n';
      cerr <<"phase file should have one number per lines in degree [0-360]\n\n";
      cerr << "output: n circular_mean vector_length p_rayleigh\n\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  
  bool with_std_input=0;
  // read from std input if no file is given as arg
  if(non_opt_arguments==0)
    {  with_std_input=1;}
  
  // for circular statistics
  double mean_dir;
  double mean_vec;
  int circ_n;
  double std; // standard deviation
  double rayleigh_p; // p value
  string deg_file_name;
  double* deg;
  int deg_lines=1000000;
  int i;
  if (with_std_input==0) // read the file
    {
      deg_file_name = argv[optind];
      if(! file_length(prog_name,deg_file_name, deg_lines))
	{
	  return 1;
	}
      deg = new double [deg_lines];
      if(! read_one_column_file(prog_name, deg_file_name, deg, deg_lines))
	{
	  delete[] deg;
	  return 1;
	}
    }
  else // read from std:cin
    {
      i=0;
      deg=new double[deg_lines];
      while (cin >> deg[i])
	{
	  /////////// check if input is valid /////////////
	  if (((deg[i] < 0) || (deg[i] > 360)) && deg[i]!=-1 )
	    {
	      cerr << prog_name << ": data should be between 0 and 360\n";
	      return 1;		
	    }
	  i++;
	  if (i>=deg_lines)
	    {
	      cerr << prog_name << ": 1000000 is the max number of data point\n";
	      return 1;
	    }
	}
      deg_lines=i;
    }
  degree_to_radian(prog_name, deg, deg_lines);
  mean_dir=radian_to_degree(mean_direction(prog_name,deg,deg_lines));
  mean_vec=mean_vector_length(prog_name,deg,deg_lines);
  circ_n=num_valid(prog_name,deg,deg_lines);
  std=circular_standard_deviation(prog_name,deg,deg_lines);
  rayleigh_p=rayleigh_test(prog_name,deg,deg_lines);
  cout << circ_n << " " << mean_dir << " " << mean_vec << " " << std << " " << rayleigh_p << "\n";
  delete[] deg;
  return 0; 
}
