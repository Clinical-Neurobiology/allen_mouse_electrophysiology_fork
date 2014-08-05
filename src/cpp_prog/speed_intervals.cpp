/****************************************************************************
Copyright (C) 2010 Kevin Allen
speed_intervals
Purpose: print intervals during which the animal was moving between
         2 speeds (low and high)
         
Arguments :        whl file
                   number pixels per cm
                   res_sampling_rate (Hz)
                   number samples (res) per position data
                   min_speed
                   max_speed
Option: -s smoothing
Compile:g++ -Wall -g -o speed_intervals speed_intervals.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:12.10.2008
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
  bool with_S_opt=false;
  bool with_s_opt=false;
  bool with_a_opt=false;
  bool with_d_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=6;
  int non_opt_arguments; // given by the user
  double smooth_speed=0;
  double smooth_position_hd=0;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "S:s:ad")) != -1)
    {
      switch (opt)
	{
	case  'S':
	  {
	    with_s_opt=true;
	    smooth_position_hd=atof(optarg);
	    break;
	  }
	case  's':
	  {
	    with_s_opt=true;
	    smooth_speed=atof(optarg);
	    break;
	  }
	case  'a':
	  {
	    with_a_opt=true;
	    break;
	  }
	case  'd':
	  {
	    with_d_opt=true;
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
      cerr 	<< argv[0] << " takes 6 arguments\n" 
		<<"whl_file pix_per_cm res_sampling_rate_hz res_sample_per_whl_sample min_speed max_speed\n" 
		<<"speed is in cm/sec\n";
      cerr << "here is an example\n";
      cerr << argv[0] << "whl_file 6.2 20000 512 5 100" << '\n';
      cerr << "Option -S: smooth the position and head direction data with gausian kernel (size of which is the arg of -S option)\n";
      cerr << "Option -s: smooth the speed data with gausian kernel (size of which is the arg of -s option)\n";
      cerr << "Option -a: calculate the angular velocity instead of linear velocity\n";
      cerr << "Option -d: read a whd file instead of whl file\n";
      cerr << "you gave " << non_opt_arguments << " arguments\n";
      return (1);
    }
  
  string whl_file_name =  argv[optind];
  ifstream whl_file;
  float px_per_cm;
  int res_sampling_rate;
  int res_samples_per_whl_sample;
  float min_speed;
  float max_speed;

  sscanf(argv[optind+1], "%f", &px_per_cm);
  sscanf(argv[optind+2], "%d", &res_sampling_rate); // in hz
  sscanf(argv[optind+3], "%i", &res_samples_per_whl_sample);
  sscanf(argv[optind+4], "%f", &min_speed);
  sscanf(argv[optind+5], "%f", &max_speed);

  double* x_whl;
  double* y_whl;
  double* hd=NULL;
  double* speed;
  int whl_lines=0;
  int look_back_max =4; // for speed in whl file
  int look_ahead_max =4; // for speed in whl file
  int max_minus_one_before_out=10;
  int minus_one=0;
  int start_int=-1;
  int end_int=-1;
  bool was_in=false;
  bool jj=false;


  if(with_a_opt==true&&with_d_opt==false)
    {
      cerr << prog_name << ": need -d to work with -a\n";
      return 1;
    }


  // read whl file 
  if(! file_length(prog_name,whl_file_name,whl_lines))
    {
      return 1;
    }
  x_whl = new double[whl_lines];
  y_whl = new double[whl_lines];
  if(with_d_opt==false)
    {
      if(! read_two_columns_file(prog_name, whl_file_name, x_whl, y_whl, whl_lines))
	{
	  delete[] x_whl;
	  delete[] y_whl;
	  return 1;
	}
    }
  if(with_d_opt==true) // read a whd file instead of whl file
    {
      hd=new double[whl_lines];
      if(! read_three_columns_file(prog_name, whl_file_name, x_whl, y_whl,hd, whl_lines))
	{
	  delete[] x_whl;
	  delete[] y_whl;
	  delete[] hd;
	  return 1;
	}
    }



  if(with_S_opt)
    {
      smooth_double_gaussian(prog_name,x_whl, whl_lines, smooth_speed, -1.0);
      smooth_double_gaussian(prog_name,y_whl, whl_lines, smooth_speed, -1.0);
      if(with_d_opt)
	smooth_double_gaussian_degrees(prog_name,hd, whl_lines,smooth_position_hd, -1.0);
    }


 // get the speed
 speed = new double [whl_lines];
 
 if(with_a_opt==false)
   {
     speed_from_whl( x_whl,
		     y_whl,
		     speed,
		     whl_lines,
		     look_back_max,
		     look_ahead_max,
		     px_per_cm,
		     res_sampling_rate,
		     res_samples_per_whl_sample);
   }
 else
   {
     angular_velocity_from_whd(hd,
			       speed,
			       whl_lines,
			       look_back_max, 
			       look_ahead_max, 
			       res_sampling_rate,
			       res_samples_per_whl_sample);
   }
 

 if (with_s_opt==true)
   {
     smooth_double_gaussian(prog_name,
			    speed,
			    whl_lines,
			    smooth_speed,
			    -1.0);
   }


 // now go through the speed data and find the period in 
 // which the speed is between min_speed and max_speed
 was_in=false;
 for (int i = 0; i < whl_lines; i++)
   {
     if (speed[i]==-1)
       {
	 minus_one++;
	 if (was_in==true && minus_one > max_minus_one_before_out)
	   { // to exit of interval when we lose track of animal
	     end_int=(i*res_samples_per_whl_sample)+res_samples_per_whl_sample;
	     was_in=false;
	     jj=false;
	     cout << start_int << " " << end_int << '\n';
	   }
       }
     if (speed[i]!=-1)
       {
	 minus_one=0;
	 if (was_in==true) // look for exit time and print
	   {
	     if (speed[i]<min_speed||speed[i]>max_speed)
	       {
		 end_int=(i*res_samples_per_whl_sample)+res_samples_per_whl_sample;
		 jj=false;
		 cout << start_int << " " << end_int << '\n';
	       }
	   }
	 if (was_in==false) // look for entry time in the speed interval
	   {
	     if(speed[i]>=min_speed&&speed[i]<=max_speed)
	       {
		 start_int=(i*res_samples_per_whl_sample)+res_samples_per_whl_sample;
		 jj=true;
	       }
	   }
	 was_in=jj;
       }
     
     // to print exit time if the animal is within speed interval and reach the end of file
     if (i==whl_lines-1 && was_in==true)
       {
	 end_int=(i*res_samples_per_whl_sample)+res_samples_per_whl_sample;
	 if (start_int != end_int)
	   {
	     jj=false;
	     cout << start_int << " " << end_int << '\n';
	   }
       }
   }
 delete[] x_whl;
 delete[] y_whl;
 delete[] speed;
 return (0);
}
