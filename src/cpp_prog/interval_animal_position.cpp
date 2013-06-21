/**************************************************************
Copyright (C) 2013 Kevin Allen
interval_animal_position
Purpose: - print time interval in res value depending on the position 
                of the animal
Author:Kevin Allen
Date:21.06.2013
***************************************************************/

#define DEBUG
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
  bool with_w_opt=false;
  bool with_h_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=1;
  int non_opt_arguments; // given by the user
  int res_samples_per_whl_sample=512; // relative to res sampling
  int which_half=1;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "w:h:")) != -1)
    {
      switch (opt)
	{
	case  'w':
	  {
	    res_samples_per_whl_sample=atoi(optarg);
	    break;
	  }
	case 'h':
	  {
	    with_h_opt=true;
	    which_half=atoi(optarg);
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
      cerr << '\n';
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr << "Usage for " << prog_name << " is \n";
      cerr << prog_name<< " resfile whlfile\n\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.whl" << '\n';
      cerr << '\n';
      cerr <<"option -w, then give the number of res samples per whl sample\n";
      cerr <<"option -h, print the intervals within which the animal was into half 1 or 2 of the open field, sliced vertically, give 1 or 2 to specify if you want first or second half\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
	return (1);
    }
  // variables for file names
  string whl_file_name;
  whl_file_name = argv[optind];

  // check if values given as opt make sense
  if(with_w_opt)
    {
      if(res_samples_per_whl_sample<1)
	{
	  cerr << prog_name <<": res_samples_per_whl_sample is smaller than 1\n";
	  return(1);
	}
    }
  if(with_h_opt)
    {
      if(which_half!=1&&which_half!=2)
	{
	  cerr << prog_name <<": which_half should be 1 or 2\n";
	  return(1);
	}
    }

  double* x_whl;
  double* y_whl;
  int start_interval;
  int end_interval;
  int whl_lines = 0;
  
  ////////////////////////////////////////////////
  /////////////// read the whl file //////
  ////////////////////////////////////////////////
  if(! file_length(prog_name,whl_file_name, whl_lines))
    {
      return 1;
    }
  x_whl = new double[whl_lines];
  y_whl = new double[whl_lines];
  if(! read_two_columns_file(prog_name, whl_file_name, x_whl, y_whl, whl_lines))
    {
      delete[] x_whl;
      delete[] y_whl;
      return 1;
    }

  if(with_h_opt)
    {
      double maxx,midx;
      // split the open field in two halves based on valid x values
      normalize_min_to_0(prog_name,x_whl,whl_lines,-1.0);
      normalize_min_to_0(prog_name,y_whl,whl_lines,-1.0);
      maxx=find_max(whl_lines,x_whl);
      midx=maxx/2;
      if(which_half==1)
	{
	  // if animal is between 0 and midx, should be included
	  for(int i = 0; i < whl_lines; i++)
	    {
	      if(x_whl[i]!=-1&&x_whl[i]<midx) // animal got in the zone
		{
		  start_interval=(i+1)*res_samples_per_whl_sample; // whl index 0 = time 520 in res
		  end_interval=start_interval;
		  while(i<whl_lines&&(x_whl[i]<midx||x_whl[i]==-1)) // if at -1 assumes it is still in zone
		    {
		      end_interval=end_interval+res_samples_per_whl_sample;
		      i++;
		    }
		  // animal just got out of the zone
		  cout << start_interval << " " << end_interval << '\n';
		}
	    }
	}
      else
	{ // if animal is between midx and maxx, should be included
	  // if animal is between 0 and midx, should be included
	  for(int i = 0; i < whl_lines; i++)
	    {
	      if(x_whl[i]!=-1&&x_whl[i]>midx) // animal got in the zone
		{
		  start_interval=(i+1)*res_samples_per_whl_sample; // whl index 0 = time 520 in res
		  end_interval=start_interval;
		  while(i<whl_lines&&(x_whl[i]>midx||x_whl[i]==-1)) // if at -1 assumes it is still in zone
		    {
		      end_interval=end_interval+res_samples_per_whl_sample;
		      i++;
		    }
		  // animal just got out of the zone
		  cout << start_interval << " " << end_interval << '\n';
		}
	    }
	}
    }
  delete[] x_whl;
  delete[] y_whl;
  return 0;
}
