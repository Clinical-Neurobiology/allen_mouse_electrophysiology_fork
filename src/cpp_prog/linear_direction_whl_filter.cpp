/****************************************************************************
Copyright (C) 2010 Kevin Allen
linear_direction_whl_filter.cpp
Purpose: print a linear whl file with only the data in one direction
Arguments :        whl file
                   direction: 1=increasing 0=decreasing
Compile:g++ -Wall -g -o linear_direction_whl_filter linear_direction_whl_filter.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:25.03.2009
****************************************************************************/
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
  string prog_name=argv[0];
  int num_arg_needed=2;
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
      cerr 	<< argv[0] << " takes " << num_arg_needed << " arguments\n" 
		<<"lin_whl_file direction\n" 
		<<"direction is either 1 or 0\n"
		<<"direction=1 for increasing values only\n"
		<<"direction=0 for decreasing values only\n";
      cerr << "example :" << prog_name << "whl_lin -1" << '\n';
      cerr << "you gave: \n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << i << " " << argv[i] << '\n';
	}
      return (1);
    }
  
  string whl_file_name =  argv[optind];
  ifstream whl_file;
  int direction;
  sscanf(argv[optind+1], "%d", &direction);
  if (direction != 1 && direction != 0)
    {
      cerr << prog_name << ": direction arg must be 1 or 0\n"
	   << "It was " << direction << '\n';
      return 1; 
    }
  if (direction == 0){direction=-1;} // so that the loop below works
  double* x_whl;
  double previous_location;
  int whl_lines=0;
  // read whl file 
  if(! file_length(prog_name,whl_file_name,whl_lines))
    {
      return 1;
    }
  x_whl = new double[whl_lines];
  if(! read_one_column_file(prog_name, whl_file_name, x_whl, whl_lines))
    {
      delete[] x_whl;
      return 1;
    }
  // print value or -1 if not right direction
  previous_location=0;
  for (int i = 0; i < whl_lines; i++)
   {
     if(x_whl[i]==-1||previous_location==-1)
       {
	 cout << -1 << '\n';
       }
     else // both are not -1
       {	
	 if ((x_whl[i]-previous_location)*direction>0)
	   {
	     cout << x_whl[i] << '\n';
	   }
	 else
	   {
	     cout << -1 << '\n';
	   }
       }
     previous_location=x_whl[i];
   }
 
 delete[] x_whl;
 return (0);
}
