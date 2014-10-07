/****************************************************************************
Copyright (C) 2014 Kevin Allen
speed.cpp
Purpose: print the path or speed in a series of epochs

Author:Kevin Allen
Date:01.08.2014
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
  bool with_S_opt=false;
  bool with_a_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=5;
  int non_opt_arguments; // given by the user
  int smooth=0;
  int smooth_position=0;
  int jede=5;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "s:S:aj:")) != -1)
    {
      switch (opt)
	{
	case  's':
	  {
	    with_s_opt=true;
	    smooth=atoi(optarg);
	    break;
	  }
	case  'S':
	  {
	    with_S_opt=true;
	    smooth_position=atoi(optarg);
	    break;
	  }
	case  'j':
	  {
	    jede=atoi(optarg);
	    break;
	  }

	case  'a':
	  {
	    with_a_opt=true;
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
      cerr << prog_name << ", prints path or speed for behavioural epochs from the whd file\n";
      cerr 	<< prog_name << " takes 4 arguments\n" 
		<<"whd_file epoch_file pix_per_cm res_sampling_rate res_sampling_rate_hz [-s <smoothing>]\n" ;
      cerr << "example:" << prog_name << " ls97-07052014-0107.whd 10 20000 400" << "\n\n";
      cerr << "Option -s: to smooth the speed, give the standard deviation of smoothing kernel (in whl samples)\n";
      cerr << "Option -S: to smooth the x and y position before calculating speed, give the standard deviation of smoothing kernel (in whl samples)\n";
      cerr << "Option -a: print angular speed\n";
      cerr << "Option -j: print only each x sample from the whd file\n";
      cerr << "you gave: \n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << i << " " << argv[i] << '\n';
	}
      return (1);
    }
  string whd_file_name;
  string epoch_file_name;
  double px_per_cm;
  int res_sampling_rate;
  int res_samples_per_whl_sample;
  int num_epochs;

  int* start=NULL;
  int* end=NULL;
  double* x=NULL;
  double* y=NULL;
  double* hd=NULL;
  double* linear_speed=NULL;
  double* angular_speed=NULL;
  int whd_lines;
  int epoch_lines;
  int look_back_max =4; // for linear_speed in whl file
  int look_ahead_max =4; // for linear_speed in whl file
  int start_epoch_index;
  int end_epoch_index;
  double time_within_ms;

  // read arguments
  whd_file_name =  argv[optind];
  epoch_file_name =  argv[optind+1];
  sscanf(argv[optind+2], "%lf", &px_per_cm);
  sscanf(argv[optind+3], "%d", &res_sampling_rate);
  sscanf(argv[optind+4], "%d", &res_samples_per_whl_sample);
  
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

 // read epoch file
 if(! file_length(prog_name,epoch_file_name,epoch_lines))
   {
     return 1;
   }
 start = new int[epoch_lines];
 end = new int[epoch_lines];
 if(! read_two_columns_file(prog_name, epoch_file_name, start, end, epoch_lines))
   {
     delete[] x;
     delete[] y;
     delete[] hd;
     delete[] start;
     delete[] end;
     return 1;
   }

 if(with_S_opt)
   {
     smooth_double_gaussian(prog_name,
			    x,
			    whd_lines,
			    smooth_position,
			    -1);
     smooth_double_gaussian(prog_name,
			    y,
			    whd_lines,
			    smooth_position,
			    -1);
   }
 
 // get the linear_speed
 linear_speed = new double [whd_lines];
 speed_from_whl(x,
		y,
		linear_speed,
		whd_lines,
		look_back_max,
		look_ahead_max,
		px_per_cm,
		res_sampling_rate,
		res_samples_per_whl_sample);
 
 // get the angular speed
 angular_speed = new double [whd_lines];
 angular_velocity_from_whd(hd,
  			   angular_speed,
  			   whd_lines,
  			   look_back_max,
  			   look_ahead_max,
  			   res_sampling_rate,
  			   res_samples_per_whl_sample);

 
 if (with_s_opt==true)
   {
     smooth_double_gaussian(prog_name,
			    linear_speed,
			    whd_lines,
			    smooth,
			    -1);
     smooth_double_gaussian(prog_name,
			    angular_speed,
			    whd_lines,
			    smooth,
			    -1);
   }


 int index=0;
 if(with_a_opt) // print the angular speed for each epoch
   {
     for (int i = 0; i < epoch_lines; i++)
       {
	 start_epoch_index=(start[i]/res_samples_per_whl_sample)-1;
	 end_epoch_index=(end[i]/res_samples_per_whl_sample)-1;
	 if(start_epoch_index<0)
	   start_epoch_index=0;
	 if(end_epoch_index>whd_lines-1)
	   {
	     cerr << prog_name << ": end of interval is after the end of whd file\n";
	     end_epoch_index=whd_lines-1;
	   }
	 time_within_ms=0;
	 index=0;
	 for(int j = start_epoch_index; j<=end_epoch_index;j++)
	   {
	     // print every 5
	     if(index%jede==0)
	       cout << i << " " << time_within_ms << " " << angular_speed[j] << '\n';
	     time_within_ms=time_within_ms+((double)res_samples_per_whl_sample/res_sampling_rate)*1000;
	     index++;
	   }
       }
   }


   
  

  delete[] x;
  delete[] y;
  delete[] hd;
  delete[] linear_speed;
  delete[] angular_speed;
  delete[] start;
  delete[] end;
  return (0);

}
