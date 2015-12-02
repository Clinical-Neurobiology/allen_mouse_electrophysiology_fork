/****************************************************************************
Copyright (C) 2010 Kevin Allen
speed.cpp
Purpose: print the speed from a whl file or print whl with speed filter
Arguments :        whl file
                   number pixels per cm
                   res_sampling_rate (Hz) 
                  
Compile:g++ -Wall -g -o speed speed.cpp ../../lib/libelectro.a
Option: -f, print the filter whl , need to be used with -l -h
        -r, then give the number of  res_samples_per_whl_sample (default=512)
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
  bool with_s_opt=false;
  bool with_f_opt=false;
  bool with_l_opt=false;
  bool with_h_opt=false;
  bool with_p_opt=false;
  bool with_d_opt=false;
  bool with_a_opt=false;
  bool with_i_opt=false;
  bool with_S_opt=false;
  string prog_name=argv[0];
  string res_file_name;
  int num_arg_needed=3;
  int non_opt_arguments; // given by the user
  int smooth=0;
  double smooth_whl=0;
  double lower_speed=0;
  double higher_speed=500;
  int res_samples_per_whl_sample=512;
  string interval_file_name;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "dS:s:fl:h:r:p:ai:")) != -1)
    {
      switch (opt)
	{
	case  'd':
	  {
	    with_d_opt=true;
	    break;
	  }
	case  'r':
	  {
	    res_samples_per_whl_sample=atoi(optarg);
	    break;
	  }
	case  's':
	  {
	    with_s_opt=true;
	    smooth=atoi(optarg);
	    break;
	  }
	case  'S':
	  {
	    with_S_opt=true;
	    smooth_whl=atof(optarg);
	    break;
	  }

	case  'f':
	  {
	    with_f_opt=true;
	    break;
	  }
	case  'l':
	  {
	    with_l_opt=true;
	    lower_speed=atof(optarg);
	    break;
	  }
	case  'h':
	  {
	    with_h_opt=true;
	    higher_speed=atof(optarg);
	    break;
	  }
	case  'p':
	  {
	    with_p_opt=true;
	    res_file_name=optarg;
	    break;
	  }
	case 'i':
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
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
      cerr << prog_name << ", by default, prints the speed (cm/sec) for each sample of the whl file\n";
      cerr << "with the -p option, it will print the speed for a list of res values\n";
      cerr << "with the -f option, it will print a whl file after filtering for speed (needs -l and -h options)\n\n";
      cerr 	<< prog_name << " takes 3 arguments\n" 
		<<"whl_file pix_per_cm res_sampling_rate_hz [-r<res_samples_per_whl_sample>] [-s <smoothing>][-f][-l <lower_speed>][-h <higher_speed>][-p <res_file>]\n" ;

      cerr << "example:" << prog_name << " ka1292-1002-0109.whl 6.2 20000" << "\n\n";
      cerr << "Option -s: to smooth the speed, give the standard deviation of smoothing kernel (in whl samples)\n"
	   << "Option -S: to smooth the whl, give the standard deviation of smoothing kernel (in whl samples)\n"
	   << "Option -r: give the number of res_samples for each whl sample (by default = 512)\n"
	   << "Option -p: give the name of a file with res value in it, will output the speed for each res value\n"
	   << "Option -f: to filter the whl for speed and then print whl file (needs the -l and -h options)\n"
	   << "Option -l: then give the lower limit of speed \"band pass\" filter\n"
	   << "Option -h: then give the higher limit of speed \"band pass\" filter\n"
	   << "Option -d: will read a whd file instead of a whl file (3 columns instead of 2, will print the 3 columns\n"
	   << "Option -a: use the angular speed instead of linear speed\n"
	   << "Option -i: use intervals, whl values outside the intervals will be set to -1,-1\n";
      cerr << "Note: smoothing of speed is done before filtering the whl_file based on speed\n";
      cerr << "you gave: \n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << i << " " << argv[i] << '\n';
	}
      return (1);
    }
  string whl_file_name =  argv[optind];
  ifstream whl_file;
  float px_per_cm;
  sscanf(argv[optind+1], "%f", &px_per_cm);
  int res_sampling_rate;
  sscanf(argv[optind+2], "%d", &res_sampling_rate); // in hz
  double* x_whl=NULL;
  double* y_whl=NULL;
  double* hd=NULL;
  double* speed=NULL;
  int* res=NULL;
  double* res_speed=NULL;
  int res_lines;
  int whl_lines=0;
  int interval_lines;
  int* start_interval;
  int* end_interval;
  int look_back_max =4; // for speed in whl file
  int look_ahead_max =4; // for speed in whl file
  if (with_f_opt==true && (with_l_opt==false ||with_h_opt==false))
    {
      cerr << prog_name << ": if you use the option -f, you need to also use -l and -h\n";
      return 1;
    }
  if(with_a_opt==true)
    if(with_d_opt==false)
      {
	cerr << "you need to use -d with -a, so that the whd file is read instead of the whl file\n";
	return 1;
      }
  if (with_f_opt==true)
    {
      if (lower_speed<0|| higher_speed<0)
	{
	  cerr << prog_name << ": lower speed and higher speed should be 0 or more\n";
	  cerr << "lower_speed: " << lower_speed << " higher_speed: " << higher_speed << "\n";
	  return 1;
	}
      if (lower_speed>higher_speed)
	{
	  cerr << prog_name << ": lower speed should be smaller or equal to higher speed\n";
	  cerr << "lower_speed: " << lower_speed << " higher_speed: " << higher_speed << "\n";
	  return 1;
	}
    }


  if (res_samples_per_whl_sample < 0)
    {
      cerr << prog_name << ": res_samples_per_whl_sample is smaller than 0\n";
      cerr << "res_samples_per_whl_sample: " << res_samples_per_whl_sample << "\n";
      return 1;
    }
  if (with_f_opt==true&&with_p_opt==true)
    {
      cerr << prog_name << ": can't be run with -f and -p at the same time\n";
      return 1;
    }
 
  if (with_p_opt)
    {
      // read the res file
      if(! file_length(prog_name,res_file_name, res_lines))
	{
	  return 1;
	}
      res = new int [res_lines];
      res_speed = new double[res_lines];
      if(! read_one_column_file(prog_name, res_file_name, res, res_lines))
	{
	  delete[] res;
	  delete[] res_speed;
	  return 1;
	}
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
      hd= new double[whl_lines];
      if(! read_three_columns_file(prog_name, whl_file_name, x_whl, y_whl,hd, whl_lines))
	{
	  delete[] x_whl;
	  delete[] y_whl;
	  delete[] hd;
	  return 1;
	}
    }

  if(with_S_opt==true) //smooth whl file
    {
      smooth_double_gaussian(prog_name,x_whl,whl_lines,smooth_whl,-1.0);
      smooth_double_gaussian(prog_name,y_whl,whl_lines,smooth_whl,-1.0);
      if(with_d_opt==true)
	smooth_double_gaussian_degrees(prog_name,hd,whl_lines,smooth_whl,-1.0);
    }


  if(with_i_opt)
    {
      // read the interval files
      if(! file_length(prog_name,interval_file_name, interval_lines))
	{
	  delete[] x_whl;
	  delete[] y_whl;
	  return 1;
	}
      // get the data in the array res_data
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
	{
	  delete[] x_whl;
	  delete[] y_whl;
	  delete[] start_interval;
	  delete[] end_interval;
	  return 1;
	}
      // make sure the intervals are sorted chronologically
      if(! check_interval_chronology(prog_name,interval_lines,start_interval,end_interval))
	{
	  delete[] x_whl;
	  delete[] y_whl;
	  delete[] start_interval;
	  delete[] end_interval;
	  return 1;
	}


      // set values in whl or whd to -1 outside the intervals
      bool rem;
      int wres;
      for(int i =0; i < whl_lines; i++)
	{
	  rem=true;
	  wres=(i+1)*res_samples_per_whl_sample;
	  for(int j =0; j < interval_lines;j++)
	    {
	      if(wres>start_interval[j]&&wres<end_interval[j])
		{
		  rem=false;
		}
	    }
	  if(rem)
	    {
	      x_whl[i]=-1.0;
	      y_whl[i]=-1.0;
	      if(with_d_opt)
		hd[i]=-1.0;
	    }
	}
    }
  

  // get the speed
  speed = new double [whl_lines];

  if(with_a_opt)
    { // angular speed
      angular_velocity_from_whd(hd,
				speed,
				whl_lines,
				look_back_max, 
				look_ahead_max, 
				res_sampling_rate,
				res_samples_per_whl_sample);
    }
  else
    { // linear speed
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
  
  if (with_s_opt==true)
    {
      smooth_double_gaussian(prog_name,
			     speed,
			     whl_lines,
			     smooth,
			     -1);
    }
  // print speed for each whl file sample
  if (with_f_opt==false&&with_p_opt==false)
    {
      for (int i = 0; i < whl_lines; i++)
	{
	  cout << speed[i] << '\n';
	}
    }
  // print the whl values when the speed is within the speed limits
  if(with_f_opt==true&&with_d_opt==false)
    {
      for (int i = 0; i < whl_lines; i++)
	{
	  if (speed[i]>=lower_speed&&speed[i]<=higher_speed) 
	    {
	      cout << x_whl[i] << " " << y_whl[i] << '\n';
	    }
	  else
	    {
	      cout << "-1 -1\n";
	    }
	}
    }
  // print the whd values when the speed is within the speed limits
  if(with_f_opt==true&&with_d_opt==true)
    {
      for (int i = 0; i < whl_lines; i++)
	{
	  if (speed[i]>=lower_speed&&speed[i]<=higher_speed) 
	    {
	      cout << x_whl[i] << " " << y_whl[i] << " " << hd[i] << '\n';
	    }
	  else
	    {
	      cout << "-1 -1 -1\n";
	    }
	}
    }
  
  // print the speed for each res value
  if(with_p_opt)
    {
      spike_position(prog_name,speed,whl_lines,res,res_lines,res_speed,res_samples_per_whl_sample);
      for(int i = 0; i < res_lines;i++)
	{
	  cout << res_speed[i] << '\n';
	}
      delete[] res;
      delete[] res_speed;
    }
  delete[] x_whl;
  delete[] y_whl;
  delete[] speed;
  if(with_d_opt==true)
    {
      delete[] hd;
    }
  return (0);
}
