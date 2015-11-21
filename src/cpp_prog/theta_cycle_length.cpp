/**************************************************************
theta_cycle_length.cpp
Purpose: print the instantaneous theta cycle length for some res values
Arguments: theta_cycle res sampling_rate
std::cout  res cycle_length_ms
Author:Kevin Allen
Date:21.11.2015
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
	   << " theta_cycle res sampling_rate\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.the.1 res_values 20000" << '\n';
      cerr << '\n';
      cerr << "output: time cycle_length_ms\n\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
	return (1);
    }
  // get the required, non-option arguments
  string theta_file_name = argv[optind];
  string res_file_name=argv[optind+1];
  int sampling_rate;
  sscanf(argv[optind+2], "%d", &sampling_rate);
  
  int* res;
  int* start_cycle;
  int* end_cycle;
  int* mid_cycle;
  double* cycle_length;
  double* res_cycle_length;

  // to know number of lines in files
  int theta_lines = 0;
  int res_lines = 0;
  /////////////////////////////////////////////
  //////////////// read the res file//////////
  /////////////////////////////////////////////
  if(! file_length(prog_name,theta_file_name, theta_lines))
    {
      return 1;
    }
  start_cycle = new int [theta_lines];
  end_cycle = new int [theta_lines];
  
  if(! read_two_columns_file(prog_name, theta_file_name, start_cycle, end_cycle, theta_lines))
    {
      delete[] start_cycle;
      delete[] end_cycle;
      return 1;
    }

  if(check_interval_chronology(prog_name, theta_lines, start_cycle,end_cycle)!=true)
    {
      cerr << prog_name << ":problem with interval chronology\n";
      delete[] start_cycle;
      delete[] end_cycle;
      return 1;
    }


  // read the res file
  if(! file_length(prog_name,res_file_name, res_lines))
    {
      return 1;
    }
  res = new int [res_lines];
  if(! read_one_column_file(prog_name, res_file_name, res, res_lines))
    {
      delete[] res;
      delete[] start_cycle;
      delete[] end_cycle;
      return 1;
    }
  if(check_data_chronology(prog_name, res, res_lines)!=true)
    {
      cerr << prog_name << ":problem with res chronology\n";
      
      delete[] start_cycle;
      delete[] end_cycle;
      delete[] res;
      return 1;
    }


  // calculate the length of each theta cycle and assigned the length to 
  // the middle point of the cycle
  mid_cycle= new int[theta_lines];
  cycle_length = new double[theta_lines];
  for(int i =0; i < theta_lines; i++)
    {
      mid_cycle[i]=start_cycle[i]+( (end_cycle[i]-start_cycle[i])/2);
      cycle_length[i]=((double)(end_cycle[i]-start_cycle[i]))/sampling_rate*1000;
    }


  // interpolate cycle length to required res values
  int prev_cycle=0;
  int cycle_index;
  res_cycle_length = new double[res_lines];
  set_array_to_value (res_cycle_length,res_lines,-1.0);
  for(int i =0; i < res_lines; i++)
    {
      cycle_index=prev_cycle;

      // if res larger than end_cycle, go to next cycle
      while(res[i]>end_cycle[cycle_index]&&cycle_index<theta_lines)
	{
	  cycle_index++;
	}

      if(res[i]>start_cycle[cycle_index]&&res[i]<=end_cycle[cycle_index])
	res_cycle_length[i]=cycle_length[cycle_index];
      
      prev_cycle=cycle_index;
    }


  for(int i = 0; i < res_lines; i++)
    {
      cout << res[i] << " " << res_cycle_length[i] << '\n';
    }






  ////////////////// free memory /////////////////////////////
  delete[] start_cycle;
  delete[] end_cycle;
  delete[] res;
  delete[] mid_cycle;
  delete[] cycle_length;
  delete[] res_cycle_length;
  return 0;
}
