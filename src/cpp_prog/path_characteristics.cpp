/****************************************************************************
Copyright (C) 2014 Kevin Allen
path_characteristics.cpp
Purpose: analyze paths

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
  string prog_name=argv[0];
  int num_arg_needed=5;
  int non_opt_arguments; // given by the user
  int smooth=0;
  int smooth_position=0;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "s:S:")) != -1)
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
      cerr << prog_name << ", prints characteristics of a path from the whd file\n";
      cerr << "duration_ms distance_cm mean_linear_velocity median_linear_velocity angular_distance mean_angular_velocity median_angular_velocity mean_distance_center median_distance_center\n";
      cerr 	<< prog_name << " takes 5 arguments\n" 
		<<"whd_file intervals pix_per_cm res_sampling_rate res_sampling_rate_hz [-s <smoothing>]\n" ;
      cerr << "example:" << prog_name << " ls97-07052014-0107.whd /tmp/int.$$ 10 20000 400" << "\n\n";
      cerr << "Option -s: to smooth the speed, give the standard deviation of smoothing kernel (in whl samples)\n";
      cerr << "Option -S: to smooth the x and y position before calculating speed, give the standard deviation of smoothing kernel (in whl samples)\n";
      cerr << "you gave: \n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << i << " " << argv[i] << '\n';
	}
      return (1);
    }
  string whd_file_name;
  string interval_file_name;
  double px_per_cm;
  int res_sampling_rate;
  int res_samples_per_whl_sample;
  int* start=NULL;
  int* end=NULL;
  double* x=NULL;
  double* y=NULL;
  double* hd=NULL;
  double* linear_speed=NULL;
  double* angular_speed=NULL;
  double* distance_center=NULL;
  double* pt=NULL;
  int interval_lines;
  int whd_lines;
  int look_back_max =4; // for linear_speed in whl file
  int look_ahead_max =4; // for linear_speed in whl file
  int start_whd_index,end_whd_index;
  int path_whd_lines;
  double path_duration_ms, path_distance_cm, mean_linear_velocity, median_linear_velocity, angular_distance_deg, mean_angular_velocity, median_angular_velocity, mean_distance_center, median_distance_center;
  double midx, midy;  

  // read arguments
  whd_file_name =  argv[optind];
  interval_file_name= argv[optind+1];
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

 // read interval file 
 if(! file_length(prog_name,interval_file_name,interval_lines))
   {
     return 1;
   }
 start = new int[interval_lines];
 end = new int[interval_lines];
  
 if(! read_two_columns_file(prog_name, interval_file_name, start, end, interval_lines))
   {
     delete[] start;
     delete[] end;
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
 
 if (with_s_opt==true)
   {
     smooth_double_gaussian(prog_name,
			    linear_speed,
			    whd_lines,
			    smooth,
			    -1);
   }

 // get the angular speed
 angular_speed = new double [whd_lines];
 angular_velocity_from_whd(hd,
  			   angular_speed,
  			   whd_lines,
  			   look_back_max,
  			   look_ahead_max,
  			   res_sampling_rate,
  			   res_samples_per_whl_sample);
 if(with_s_opt==true)
   {
     smooth_double_gaussian(prog_name,
			    linear_speed,
			    whd_lines,
			    smooth,
			    -1);
   }



 // calculate distance from center of the environment
 distance_center = new double[whd_lines];
 midx=find_min(whd_lines,x,-1.0) + ((find_max(whd_lines,x)-find_min(whd_lines,x,-1.0))/2);
 midy=find_min(whd_lines,y,-1.0) + ((find_max(whd_lines,y)-find_min(whd_lines,y,-1.0))/2);

 for(int i = 0; i < whd_lines;i++)
   distance_center[i]=-1.0;
 for(int i = 0; i < whd_lines;i++)
   {
     if(x[i]!=-1.0&&y[i]!=-1.0)
       {
	 distance_center[i]=distance(midx, midy, x[i], y[i])/px_per_cm;
       }
   }




 //double path_distance_cm, mean_linear_velocity, median_linear_velocity, angular_distance_deg, mean_angular_velocity, median_angular_velocity;
 for(int i=0; i<interval_lines;i++)
   {
     path_duration_ms=(double)(end[i]-start[i])/(double)res_sampling_rate*1000;
     start_whd_index=(start[i]/res_samples_per_whl_sample)-1;
     if(start_whd_index<0)
       start_whd_index=0;
     end_whd_index=(end[i]/res_samples_per_whl_sample)-1;
     if(end_whd_index>=whd_lines)
       {
	 cerr << prog_name << ": end_index>=whd_lines\n";
	 delete[] x;
	 delete[] y;
	 delete[] hd;
	 delete[] linear_speed;
	 delete[] angular_speed;
	 return 1;
       }
     
     path_whd_lines=end_whd_index-start_whd_index;

     
     // linear
     pt=linear_speed+start_whd_index; // use a pointer to access the path data
     mean_linear_velocity=mean(path_whd_lines, pt,-1.0);
     path_distance_cm=mean_linear_velocity*(path_duration_ms/1000);
     median_linear_velocity=median(path_whd_lines,pt,-1.0);
     // angular
     pt=angular_speed+start_whd_index; // use a pointer to access the path data
     mean_angular_velocity=mean(path_whd_lines,pt,-1.0);
     angular_distance_deg=mean_angular_velocity*(path_duration_ms/1000);
     median_angular_velocity=median(path_whd_lines,pt,-1.0);
     // distance center
     pt=distance_center+start_whd_index;
     mean_distance_center=mean(path_whd_lines, pt,-1.0);
     median_distance_center=median(path_whd_lines,pt,-1.0);
     // print
     cout << path_duration_ms << " " 
	  << path_distance_cm << " " 
	  << mean_linear_velocity << " " 
	  << median_linear_velocity << " "
	  << angular_distance_deg << " " 
	  << mean_angular_velocity << " " 
	  << median_angular_velocity << " " 
	  << mean_distance_center << " "
	  << median_distance_center << '\n';
   }

  
 delete[] x;
 delete[] y;
 delete[] hd;
 delete[] linear_speed;
 delete[] angular_speed;
 delete[] distance_center;
 return (0);
}
