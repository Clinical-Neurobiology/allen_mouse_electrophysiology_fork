/****************************************************************************
Copyright (C) 2014 Kevin Allen
speed.cpp
Purpose: print intervals of epochs with a certain characteristic,
         for examples immobility epochs

Author:Kevin Allen
Date:08.05.2014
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
  bool with_I_opt=false;
  bool with_i_opt=false;
  bool with_a_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=4;
  int non_opt_arguments; // given by the user
  int smooth=0;
  int smooth_position=0;
  double min_epoch_duration_ms = 100;
  double linear_speed_immobility_threshold = 2; // cm per sec
  double angular_speed_immobility_threshold = 5; // deg per sec
  string interval_file_name;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "s:S:Ii:m:aA:L:")) != -1)
    {
      switch (opt)
	{
	case  'A':
	  {
	    angular_speed_immobility_threshold=atof(optarg);
	    break;
	  }
	case  'L':
	  {
	    linear_speed_immobility_threshold=atof(optarg);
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
	    smooth_position=atoi(optarg);
	    break;
	  }
	case  'm':
	  {
	    min_epoch_duration_ms=atof(optarg);
	    break;
	  }

	case  'I':
	  {
	    with_I_opt=true;
	    break;
	  }
	case  'a':
	  {
	    with_a_opt=true;
	    break;
	  }
	case 'i':
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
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
      cerr << prog_name << ", prints intervals for behavioural epochs from the whd file\n";
      cerr 	<< prog_name << " takes 4 arguments\n" 
		<<"whd_file pix_per_cm res_sampling_rate res_sampling_rate_hz [-s <smoothing>]\n" ;
      cerr << "example:" << prog_name << " ls97-07052014-0107.whd 10 20000 400" << "\n\n";
      cerr << "Option -s: to smooth the speed, give the standard deviation of smoothing kernel (in whl samples)\n";
      cerr << "Option -S: to smooth the x and y position before calculating speed, give the standard deviation of smoothing kernel (in whl samples)\n";
      cerr << "Option -I: detect immobility epochs\n";
      cerr << "Option -i: only epochs within the intervals will be printed\n";
      cerr << "Option -m: minimum duration of an epoch in ms\n";
      cerr << "Option -a: print angular speed\n";
      cerr << "Option -A: set angular_speed_immobility_threshold\n";
      cerr << "Option -L: set linear_speed_immobility_threshold\n";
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
  int num_epochs;

  int* start=NULL;
  int* end=NULL;
  double* x=NULL;
  double* y=NULL;
  double* hd=NULL;
  double* linear_speed=NULL;
  double* angular_speed=NULL;
  int* start_interval;
  int* end_interval;
  int interval_lines;
  int whd_lines;
  int look_back_max =4; // for linear_speed in whl file
  int look_ahead_max =4; // for linear_speed in whl file
  int start_whd_index,end_whd_index;
 
  double epoch_duration_ms;
  double ms_per_whd_sample;
  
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
 
 ms_per_whd_sample=((double)res_samples_per_whl_sample/res_sampling_rate)*1000;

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
   
  /////////////////////////////////////////////////
  //////////////// read the interval file//////////
  /////////////////////////////////////////////////
  if(with_i_opt==true)
    {
      if(! file_length(prog_name,interval_file_name, interval_lines))
	{
	  delete[] x;
	  delete[] y;
	  delete[] hd;
	  delete[] linear_speed;
	  delete[] angular_speed;
	  return 1;
	}
      // get the data in the array res_data
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
	{
	  delete[] x;
	  delete[] y;
	  delete[] hd;
	  delete[] linear_speed;
	  delete[] angular_speed;
	  delete[] start_interval;
	  delete[] end_interval;
	  return 1;
	}
    }
  else // if the option interval was not given, make an interval covering all session
    {
      interval_lines=1;
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      start_interval[0]= 0;
      end_interval[0] = (whd_lines+1)*res_samples_per_whl_sample; // include all whd data points in analysis
    }
  
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,interval_lines,start_interval,end_interval))
    {
      	  delete[] x;
	  delete[] y;
	  delete[] hd;
	  delete[] linear_speed;
	  delete[] angular_speed;
	  delete[] start_interval;
	  delete[] end_interval;
	  return 1;
    }


  if(with_a_opt)
    {
      for(int i = 0; i < whd_lines; i++)
	{
	  cout << angular_speed[i] << '\n';
	}
    }
 
  if(with_I_opt) //detect epochs of immobility
    {
      num_epochs=0;
      // look how many epochs there are
      for(int i = 0; i < whd_lines; i++)
	{
	  if(linear_speed[i]!=-1.0&& 
	     linear_speed[i] < linear_speed_immobility_threshold && 
	     angular_speed[i] < angular_speed_immobility_threshold)
	    {
	      start_whd_index=i;
	      while(i<whd_lines && 
		    linear_speed[i] != -1.0 &&
		    linear_speed[i] < linear_speed_immobility_threshold && 
		    angular_speed[i] < angular_speed_immobility_threshold)
		{
		  i++;
		}
	      end_whd_index=i-1;
	      epoch_duration_ms=(end_whd_index-start_whd_index)*ms_per_whd_sample;
	      if(epoch_duration_ms>min_epoch_duration_ms)
		{// valid epoch
		  num_epochs++;
		}
	    }
	}
      if(num_epochs>0)
	{
	  start = new int[num_epochs];
	  end = new int[num_epochs];
	  num_epochs=0;
	  // look how many epochs there are
	  for(int i = 0; i < whd_lines; i++)
	    {
	      if(linear_speed[i]!=-1.0&& 
		 linear_speed[i] < linear_speed_immobility_threshold && 
		 angular_speed[i] < angular_speed_immobility_threshold)
		{
		  start_whd_index=i;
		  while(i<whd_lines && 
			linear_speed[i] != -1.0 &&
			linear_speed[i] < linear_speed_immobility_threshold && 
			angular_speed[i] < angular_speed_immobility_threshold)
		    {
		      i++;
		    }
		  end_whd_index=i-1;
		  epoch_duration_ms=(end_whd_index-start_whd_index)*ms_per_whd_sample;
		  if(epoch_duration_ms>min_epoch_duration_ms)
		    {
		      start[num_epochs]=(start_whd_index+1)*res_samples_per_whl_sample;
		      end[num_epochs]=(end_whd_index+1)*res_samples_per_whl_sample;
		      num_epochs++;
		    }
		}
	    }
	  // print the epochs that are within an interval
	  for(int i = 0; i < num_epochs;i++)
	    {
	      for(int j = 0; j < interval_lines;j++)
		{
		  if(start[i]>start_interval[j]&&end[i]<end_interval[j])
		    {
		      cout << start[i] << " " << end[i] << '\n';
		      j=interval_lines;
		    }
		}
	    }
	  delete[] start;
	  delete[] end;
	}
    }
  

  delete[] x;
  delete[] y;
  delete[] hd;
  delete[] linear_speed;
  delete[] angular_speed;
  delete[] start_interval;
  delete[] end_interval;
  return (0);
}
