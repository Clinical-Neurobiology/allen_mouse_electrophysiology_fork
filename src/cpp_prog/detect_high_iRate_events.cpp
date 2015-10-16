/**************************************************************
Copyright (C) 2014 Kevin Allen
Source file: detect_high_iRate_events.cpp
Purpose: detect periods of high iRate, using a quantile threshold
         does it cell by cell, iRate array is loaded from file
Arguments: iRate.file sampling_rate quantile.iRate.threshold
std::cout  start.time peak.time end.time iRate.peak
Author:Kevin Allen
Date:25.07.2014
***************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <math.h>
#include <iomanip>
#include <unistd.h> // gnu c library
#include "libelectro.h"
#include "../../config.h"
using namespace std;

// function to sort double with qsort
int cmp(const void *x, const void *y)
{
  double xx = *(double*)x, yy = *(double*)y;
  if (xx < yy) return -1;
  if (xx > yy) return  1;
  return 0;
}


/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  // parce the arguments from the command line
  int num_arg_needed=3; // required
  int non_opt_arguments; // given by the user
  string whd_file_name; // 
  string trial_file_name;
  string interval_file_name;
  int res_samples_per_whl_sample=400; // relative to res sampling
  char *prog_name=argv[0];
  int opt; // to get the option
  bool with_h_opt=false;
  bool with_t_opt=false;
  bool with_i_opt=false;
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "h:w:t:")) != -1)
    {
      switch (opt)
	{
	case  'h':
	  {
	    with_h_opt=true;
	    whd_file_name=optarg;
	    break;
	  }
	case  't':
	  {
	    with_t_opt=true;
	    trial_file_name=optarg;
	    break;
	  }
	case  'w':
	  {
	    res_samples_per_whl_sample=atoi(optarg);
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
      cerr << prog_name
	   << "iRate.file res_sampling_rate quantile.iRate.threshold\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.iRate.2 20000 95" << '\n';
      cerr <<"The time in iRate.file is assumed to be in res values\n";
      cerr <<"option -w, will in addition output x y hd of each event peak\n";
      cerr <<"option -t, will read trial file and output the trial number, condition and within trial time for each event\n";
      cerr <<"option -h, will add x y hd angular speed to output\n";
      cerr <<"trial.file has 4 columns: trial_no condition start.res end.res\n";
      cerr << '\n';
      cerr << "output: start.time peak.time end.time peak.iRate\n\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
	return (1);
    }

  // get the required, non-option arguments
  string iRate_file_name = argv[optind];
  int res_sampling_rate;
  double quantile_threshold;
  sscanf(argv[optind+1], "%d", &res_sampling_rate);
  sscanf(argv[optind+2], "%lf", &quantile_threshold);

  if (res_sampling_rate<10)
    {
      cerr << prog_name << ", res_sampling_rate is below 10 Hz\n";
      cerr << "res_sampling_rate: " << res_sampling_rate << '\n';
      return (1);
    }

  if (quantile_threshold<=0|| quantile_threshold >= 100)
    {
      cerr << prog_name << ", quantile_threshold should be between 0 and 100\n";
      cerr << "quantile_threshold: " << quantile_threshold << '\n';
      return (1);
    }
  if (res_samples_per_whl_sample<10 || res_samples_per_whl_sample>2000)
    {
      cerr << prog_name << ", res_samples_per_whl_sample is not between 10 and 2000\n";
      cerr << "res_samples_per_whl_sample: " << res_samples_per_whl_sample << '\n';
      return(1);
    }

  double* time_point_res;
  double* iRate;
  double* iRate_sorted;
  int iRate_lines;
  int index_threshold;
  double iRate_threshold;
  double* x_whd = NULL;
  double* y_whd = NULL;
  double* hd_whd = NULL;
  double* x_event = NULL;
  double* y_event = NULL;
  double* hd_event = NULL;
  double* ang_speed = NULL;
  double* ang_speed_event = NULL;
  int whd_lines;
  int* trial_no = NULL;
  string* condition = NULL;
  int* start_trial = NULL;
  int* end_trial = NULL;
  int trial_lines;
  int* trial_no_event = NULL;
  string* condition_event = NULL;
  int* within_trial_time_event = NULL;
  /////////////////////////////////////////////
  //////////////// read the res file//////////
  /////////////////////////////////////////////
  if(! file_length(prog_name,iRate_file_name, iRate_lines))
   {
     return 1;
   }
  iRate = new double [iRate_lines];
  iRate_sorted = new double[iRate_lines];
  time_point_res = new double [iRate_lines];
  if(! read_two_columns_file(prog_name, iRate_file_name, time_point_res,iRate, iRate_lines))
   {
     delete[] iRate;
     delete[] iRate_sorted;
     delete[] time_point_res;
     return 1;
   }

  if(with_h_opt) // read whd file
    {
      if(! file_length(prog_name,whd_file_name, whd_lines))
	{
	  delete[] iRate;
	  delete[] iRate_sorted;
	  delete[] time_point_res;
	  return 1;
	}
      x_whd = new double[whd_lines];
      y_whd = new double[whd_lines];
      hd_whd = new double[whd_lines];
      if(! read_three_columns_file(prog_name, whd_file_name, x_whd, y_whd, hd_whd,whd_lines))
	{
  	  delete[] iRate;
	  delete[] iRate_sorted;
	  delete[] time_point_res;
	  delete[] x_whd;
	  delete[] y_whd;
	  delete[] hd_whd;
	  return 1;
	}
    }

  if(with_t_opt) // read the trial file
    {
      if(! file_length(prog_name,trial_file_name,trial_lines))
	{
	  delete[] iRate;
	  delete[] iRate_sorted;
	  delete[] time_point_res;
	  if(with_h_opt)
	    {
	      delete[] x_whd;
	      delete[] y_whd;
	      delete[] hd_whd;
	    }
	  return 1;
	}

      trial_no=new int[trial_lines];
      condition= new string[trial_lines];
      start_trial= new int[trial_lines];
      end_trial= new int[trial_lines];

      if(! read_four_columns_file(prog_name, trial_file_name, trial_no, condition, start_trial,end_trial,trial_lines))
	{
  	  delete[] iRate;
	  delete[] iRate_sorted;
	  delete[] time_point_res;
	  delete[] trial_no;
	  delete[] condition;
	  delete[] start_trial;
	  delete[] end_trial;
	  if(with_h_opt)
	    {
	      delete[] x_whd;
	      delete[] y_whd;
	      delete[] hd_whd;
	    }
	  return 1;
	}
    }



  // calculate the x quantile for the iRate array
  for(int i=0; i < iRate_lines; i++)
    iRate_sorted[i]=iRate[i];
  qsort(iRate_sorted, iRate_lines, sizeof(iRate[0]), cmp);
  index_threshold=(int)(iRate_lines*(quantile_threshold/100));
  iRate_threshold=iRate_sorted[index_threshold];
  // cout << "iRate_lines: " << iRate_lines << '\n';
  // cout << "index_threshold: " << index_threshold << '\n';
  // cout << "iRate_threshold: " << iRate_threshold << '\n';


  // detect the high iRate events
  int ei;
  int* start_index;
  int* peak_index;
  int* end_index;
  int* event_length;
  int* peak_res;
  double* iRate_peak;

  int num_events=0,event_index=0;
  double* double_ptr;
  
  // get the number of events
  for(int i=0; i<iRate_lines;i++)
    {
      // find a pixel above the threshold
      if(iRate[i]>iRate_threshold)
	{
	  // look forward until it goes below threshold or arrives at the end
	  ei=i;
	  // if next bin is part of event, add the bin
	  while(ei+1<iRate_lines && iRate[ei+1]>iRate_threshold)
	    {
	      ei++;
	    }
	  num_events++;
	  i=ei;
	}
    }

  start_index=new int[num_events];
  end_index=new int[num_events];
  peak_index=new int[num_events];
  event_length=new int[num_events];
  iRate_peak=new double[num_events];
  peak_res= new int[num_events];


  // get the events
  for(int i=0; i<iRate_lines;i++)
    {
      // find a pixel above the threshold
      if(iRate[i]>iRate_threshold)
	{
	  // look forward until it goes below threshold or arrives at the end
	  start_index[event_index]=i;
	  end_index[event_index]=i;
	  // if next bin is part of event, add the bin
	  while(end_index[event_index]+1<iRate_lines && iRate[end_index[event_index]+1]>iRate_threshold)
	    {
	      end_index[event_index]++;
	    }
	  event_length[event_index]=end_index[event_index]-start_index[event_index]+1;
	  double_ptr=iRate+i;
	  peak_index[event_index]=find_max_index(event_length[event_index],double_ptr)+i;
	  iRate_peak[event_index]=iRate[peak_index[event_index]];
	  peak_res[event_index]=time_point_res[peak_index[event_index]];
	  i=end_index[event_index];
	  event_index++;
	}
    }
  
  
  if(with_h_opt) // get x y hd of events
    {
      int interval_lines=1;
      int* start_interval;
      int* end_interval;
      
      x_event = new double[num_events];
      y_event = new double[num_events];
      hd_event = new double[num_events];
      ang_speed_event = new double[num_events];
      ang_speed = new double[whd_lines];
      interval_lines=1;
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      start_interval[0]= 0;
      end_interval[0] = peak_res[num_events-1] + 1; // get the largest res value and add 1 to analys all events

      spike_position(prog_name,
		     x_whd,
		     y_whd,
		     whd_lines,
		     peak_res,
		     num_events,
		     x_event,
		     y_event,
		     res_samples_per_whl_sample,
		     start_interval,
		     end_interval,
		     interval_lines);

      spike_head_direction(prog_name,
			   hd_whd,
			   whd_lines,
			   peak_res,
			   num_events,
			   hd_event,
			   res_samples_per_whl_sample);
      // get angular velocity
      angular_velocity_from_whd(hd_whd, ang_speed, whd_lines, 3, 3, res_sampling_rate,res_samples_per_whl_sample);
      // get angular velocity for individual event, use function for linear position
      spike_position(prog_name,
		     ang_speed,
		     whd_lines,
		     peak_res,
		     num_events,
		     ang_speed_event,
		     res_samples_per_whl_sample,
		     start_interval,
		     end_interval,
		     interval_lines);
     
      delete[] start_interval;
      delete[] end_interval;
    }
  
  if(with_t_opt)
    {
      trial_no_event = new int[num_events];
      condition_event = new string[num_events];
      within_trial_time_event = new int[num_events];
      for(int i = 0; i < num_events;i++)
	{
	  trial_no_event[i]=-1;
	  condition_event[i]="na"; // by default
	  within_trial_time_event[i]=-1;
	}
      
      for(int i = 0; i < num_events;i++)
	{
	  for(int j =0; j < trial_lines;j++)
	    {
	      if(peak_res[i]>=start_trial[j]&&peak_res[i]<end_trial[j])
		{
		  trial_no_event[i]=trial_no[j];
		  condition_event[i]=condition[j];
		  within_trial_time_event[i]=peak_res[i]-start_trial[j];
		}
	    }
	}
    }
 
  // print the events
  for(int i=0; i<num_events;i++)
    {
      cout << setprecision(12) << time_point_res[start_index[i]] << " " << time_point_res[peak_index[i]] << " " << time_point_res[end_index[i]] << " " << iRate_peak[i];
      if(with_h_opt)
	cout << " " <<  x_event[i] << " " << y_event[i] << " " << hd_event[i] << " " << ang_speed_event[i];
      if(with_t_opt)
	cout << " " <<  trial_no_event[i] << " " << condition_event[i] << " " << within_trial_time_event[i];
      cout << "\n";
    }

  if(with_t_opt)
    {
      delete[] trial_no;
      delete[] condition;
      delete[] start_trial;
      delete[] end_trial;
      delete[] trial_no_event;
      delete[] condition_event;
      delete[] within_trial_time_event;
    }
  if(with_h_opt)
    {
      delete[] x_whd;
      delete[] y_whd;
      delete[] hd_whd;
      delete[] x_event;
      delete[] y_event;
      delete[] hd_event;
      delete[] ang_speed_event;
      delete[] ang_speed;
    }
  delete[] start_index;
  delete[] end_index;
  delete[] peak_index;
  delete[] event_length;
  delete[] iRate_peak;
  delete[] peak_res;
  delete[] iRate;
  delete[] iRate_sorted;
  delete[] time_point_res;
  return 0;
}
