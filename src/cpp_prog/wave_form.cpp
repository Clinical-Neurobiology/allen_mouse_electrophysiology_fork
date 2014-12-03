/**************************************************************
Copyright (C) 2010 Kevin Allen
Source file: wave_form.cpp
Purpose: print the average wave form surrounding time points
          Can work on many data files at the same time, using the opt -f
Arguments: raw_file.dat event_file num_channels channel_interest win_size_ms sampling_rate[-t] [-n][-i interval_file][-f][-s]
Compile:g++ -Wall -g wave_form wave_form.cpp ../../lib/libelectro.a -lm -lfftw3 
std::cout mean se
Author:Kevin Allen
Date:01.11.2009
***************************************************************/
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <math.h>
#include <unistd.h> // gnu c library
#include <cmath>
#include "libelectro.h"
#include "../../config.h"
using namespace std;

/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  // parce the arguments from the command line
  int num_arg_needed=6; // required
  int non_opt_arguments; // given by the user
  char *prog_name=argv[0];
  double low_band_pass=0;
  double high_band_pass=0;
  double divider_mv=1; // to divide the data points to get mv instead of arbitrary scale
  double interval_ms_per_data_point=0; // to resample the wave
  double refractory_ms=1;
  string interval_file_name;
  bool with_i_opt=false; // flag to give a file with intervals to work on
  bool with_n_opt=false; // flag to normalized the mean to 0
  bool with_m_opt=false; // to normalized from 0 to 1
  bool with_l_opt=false; // lower limit of band pass filtering
  bool with_h_opt=false; // higher limit of band pass filtering
  bool with_f_opt=false; // use many files instead of one
  bool with_s_opt=false; // to have the window start at the event time
  bool with_t_opt=false; // output will be "time value"
  bool with_d_opt=false; // divide the ouput by a number to get mv scale
  bool with_v_opt=false; // assume the mean wave form is a spike and will output spike amplitude, spike width at 25% of max amplitude
  bool with_e_opt=false; // print the number of events on which calculation of the mean wave is performed.
  bool with_y_opt=false; // resample the wave form to have a given number of ms between each time point of the wave.
  bool with_r_opt=false; // do not include spikes for which the previous spike is within x ms
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "eftnmsl:h:i:d:vy:r:")) != -1)
    {
      switch (opt)
	{
	case 'n': // normalized histo mean = 0
	  {
	    with_n_opt=true;
	    break;
	  }
	case 'm': // normalized histo from 0 to 1
	  {
	    with_m_opt=true;
	    break;
	  }
	case 'l': // to do filtering
	  {
	    with_l_opt=true;
	    low_band_pass=atof(optarg);
	    break;
	  }
	case 'h': // to do filtering
	  {
	    with_h_opt=true;
	    high_band_pass=atof(optarg);
	    break;
	  }
	case 'i': // for the interval file
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
	  }
	case 'f': // work with many data file
	  {
	    with_f_opt=true;
	    break;
	  }
	case 'e': // print the number of events
	  {
	    with_e_opt=true;
	    break;
	  }

	case 'v': // print spike amplitude and spike duration
	  {
	    with_v_opt=true;
	    break;
	  }
	case 's': // window start at event
	  {
	    with_s_opt=true;
	    break;
	  }
	case 'd': // to do filtering
	  {
	    with_d_opt=true;
	    divider_mv=atof(optarg);
	    break;
	  }
	case 'y': // resample the wave form to fix time interval
	  {
	    with_y_opt=true;
	    interval_ms_per_data_point=atof(optarg);
	    break;
	  }
	case 't': // pritn the time value output
	  {
	    with_t_opt=true;
	    break;
	  }
	case 'r': // spike outside burst
	  {
	    with_r_opt=true;
	    refractory_ms=atof(optarg);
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
      cerr << "print the mean wave form\n";
      cerr << "Usage for " << prog_name << " is \n";
      cerr << prog_name
	   << " file.dat file.event num_channels channels_interest win_size_in_ms sampling_rate [-n][-f][-i][-s][-l lowfreq] [-h highfreq][-t]\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404_01.dat jc24-1404_01.event 25 1 200 20000" << '\n';
      cerr << '\n';
      cerr << "window size need to be even number\n";
      cerr <<"file.dat is a typical dat file\n"
	   <<"file.events is a list of time stamps for events one per line\n"
	   <<"channel of interest index starts at 0\n\n";
      cerr <<"Option -i, then give the name of a file containing intervals\n";
      cerr <<"Option -n, normalized the output so that the mean is 0, remove dc shift\n";
      cerr <<"Option -m, normalized the output so that min = 0 and max = 1\n";
      cerr <<"Option -l -h, give the low and high limit of band pass filtering if needed\n";
      cerr <<"Option -f, change the first argument from the name of a dat file to the name of a file containing a list of dat files.\n" ;
      cerr <<"Option -t, will output time_in_ms value\n";
      cerr <<"option -y, will interpolate the wave form to set it to a given interval between each time samples\n";
      cerr <<"Option -s, the window will start at the event time\n";
      cerr <<"Option -d, give a number by which to divide the output to optain the wanted scale (e.g. mV)\n";
      cerr <<"Option -v, print the spike amplitude and duration (ms) at 25% of maximum amplitude, duration before trough, duration after trough, peak from baseline before trough, peak from baseline after trough, peak amplitude asymmetry, ms peak from baseline pre to trough and ms peak from baseline post to trough.\n";
      cerr <<"Option -f, works with a list of dat files\n";
      cerr <<"Option -e, print the number of events on which the mean wave form in calculated\n";
      cerr <<"Option -r, will only consider spikes for which the previous spikes was more than x ms away, give the number of ms as argument.\n";
      cerr << "output: mean\n\n";
      cerr << "you gave " << non_opt_arguments << " arg and it needs " << num_arg_needed << "\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  // get the required, non-option arguments
  string file_name = argv[optind];
  string* data_file_name;
  int data_file_lines;
  
  struct group_data_file_si gdf;

  short int* file_data;
  string event_file_name =  argv[optind+1];
  int num_channels;
  int channel_to_scan;
  int window_size_ms; // in ms
  int window_size; // in res
  double time_ms; // for output
  int sampling_rate;
  int start;
  int end;
  sscanf(argv[optind+2], "%d", &num_channels);
  sscanf(argv[optind+3], "%d", &channel_to_scan);
  sscanf(argv[optind+4], "%d", &window_size_ms);
  sscanf(argv[optind+5], "%d", &sampling_rate);
  window_size=window_size_ms*sampling_rate/1000;
  // to get oscillation data form the files
  int* events; // store the values from the oscillation file
  int event_lines = 0;
  int m=32768; // for fft
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int interval_lines;
  bool is_within_interval; // true if is within the interval list
  int max_samples_per_read = sampling_rate*10; // 10 sec
  // variables to get the wave forms and and make the average and se
  double* wave;
  int num_valid_events;
  int start_index_data;
  int end_index_data;
  int min_iti_res;

  // check validity of arg
  if ( 0 != window_size % 2)
    {
      cerr << prog_name << ", window_size_ms*sampling_rate/1000 needs to be even number, was " << window_size << '\n';
      return(1);
    }
  if (num_channels < 1)
    {
      cerr << prog_name << ", num_channels is < 1: " << num_channels << '\n';
      return(1);
    }
  if (channel_to_scan >= num_channels)
    {
      cerr << prog_name << ", channel_to_scan >= num_channls: " << channel_to_scan << " >= " << num_channels << '\n';
      return(1);
    }
  if (channel_to_scan < 0)
    {
      cerr << prog_name << ", channel_to_scan < 0: " << channel_to_scan << " < 0" << '\n';
      return(1);
    }
  if (window_size<2) 
    {
      cerr << prog_name << ", window_size_ms is < 2: " << window_size_ms << '\n';
      return(1);
    }
  if (with_h_opt!=with_l_opt)
    {
      cerr << prog_name << ": If you use the option l, you must also use the option h\n";
      return(1);
    }
  if (with_d_opt==true&&with_m_opt==true)
    {
      cerr << prog_name<< ": using -d and -m together does not make much sense, does it?\n";
    }
  if (with_h_opt)
    {
      if (low_band_pass < 0 || low_band_pass > sampling_rate/2)
	{
	  cerr << "low_band_pass should be larger or equal to 0 and not larger than  " << sampling_rate/2 << "\n";
	  cerr << "you gave low " << low_band_pass << " and high " << high_band_pass << '\n';
	  cerr <<  "in print_filter_channel\n" ;
	  return 1;
	}
      
      if (high_band_pass < low_band_pass || high_band_pass > sampling_rate/2)
	{
	  cerr << "high_band_pass should be between " << low_band_pass << " and " << sampling_rate/2 << "\n";
	  cerr <<  "in print_filter_channel\n" ;
	  return 1;
	}
    }
  if (with_v_opt)
    { // option for spike amplitude and duration
      
      if(window_size_ms<3)
	{
	  // you need at least 3 ms to get some time outside the spike to establish the baseline. 2 ms can lead to problem
	  cerr << prog_name << ": window_size_ms should not be smaller than 3 when using -v option, now is " << window_size_ms << "\n";
	  return 1;
	}
      if(with_l_opt==false)
      	{
      	  // Why is that? Most likely because if there is phase locking to some oscillation the asymetry of the spike will be misleading
      	  cerr << prog_name << ": you should use a high pass filter to calculate the spike amplitude and duration\n";
      	  return 1;
      	}
      if(low_band_pass<80)
      	{
      	  cerr << prog_name << ": low_band_pass should be at least 80 Hz to calculate the spike amplitude and duration\n";
      	  return 1;
      	}
      if(with_s_opt==true)
	{
	  cerr << prog_name << ": you should probably not use -s with -v\n";
	  return 1;
	}
    }
  
  if(with_y_opt)
    {
      if(interval_ms_per_data_point<=0)
	{
	  cerr << prog_name << ": interval_ms_per_data_point should be larger than 0 but you gave " << interval_ms_per_data_point << "\n";
	  return 1;
	}
      if(interval_ms_per_data_point>window_size_ms)
	{
	  cerr << prog_name << ": interval_ms_per_data_point should be smaller than " << window_size_ms << " but you gave " << interval_ms_per_data_point << "\n";
	  return 1;
	}
    }

  if(with_r_opt)
    {
      if(refractory_ms <=0)
	{
	  cerr << prog_name << ": refractory_ms with option -r is smaller or equal to 0: " << refractory_ms <<"\n";
	  return 1;
	}
    }


  /////////////////////////////////////////////////
  /// read the file from argv 1 ////
  /////////////////////////////////////////////////
  if (with_f_opt==true) // argv 1 is a file with a list of file name in it
    {
      // read the file and get the data file names
      if(! file_length(prog_name,file_name,data_file_lines))
	{
	  return 1;
	}
      data_file_name = new string [data_file_lines];
      if(! read_one_column_file(prog_name, file_name, data_file_name,data_file_lines))
	{
	  delete[] data_file_name;
	  return 1;
	}
    }
  else // argv 1 is the data file
    {
      data_file_lines=1;
      data_file_name = new string [data_file_lines];
      data_file_name[0]=file_name;
    }

  // initialize the group of files to get the raw data from
  if(init_group_data_file_si(&gdf,data_file_name,data_file_lines,num_channels)!=0)
    {
      delete[] data_file_name;
      return 1;
    }

  // read the event file
  if(! file_length(prog_name,event_file_name,event_lines))
    {
      delete[] data_file_name;
      return 1;
    }
  // get the data in the array res_data
  events = new  int[event_lines];
  if(! read_one_column_file(prog_name, event_file_name, events, event_lines))
    {
      delete[] data_file_name;
      delete[] events;
      return 1;
    }
  // make sure the events sorted chronologically
  if(!  check_data_chronology(prog_name,events, event_lines))
    {
      delete[] data_file_name;
      delete[] events;
      return 1;
    }
  if(with_r_opt)
    {
      // remove events for which the previous events was within x ms
      min_iti_res=(int)(refractory_ms*sampling_rate/1000);
      
      int* e  = new int[event_lines]; // tmp array for valid events
      int ve=0; // valid events counter
      // don't consider the first event it is possible that we missed something before
      for(int i = 1; i < event_lines;i++)
	{
	  if(events[i]-events[i-1]>min_iti_res)
	    {
	      e[ve]=events[i];
	      ve++;
	    }
	}
      // copy back into events array
      for(int i = 0; i < ve;i++)
	events[i]=e[i];
      // set the new length of the array
      event_lines=ve;
      // delete tmp array
      delete[] e;
    }




  
  /////////////////////////////////////////////////
  //////////////// read the interval file//////////
  /////////////////////////////////////////////////
  if(with_i_opt==true)
    {
      if(! file_length(prog_name,interval_file_name, interval_lines))
	{
	  delete[] data_file_name;
	  delete[] events;
	  return 1;
	}
      // get the data in the array res_data
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
	{
	  delete[] data_file_name;
	  delete[] events;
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
      end_interval[0] =gdf.num_samples_all_files; // get the largest res value and add 1 to analys all spikes
    }
  
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,interval_lines,start_interval,end_interval))
    {
      delete[] data_file_name;
      delete[] events;
      delete[] start_interval;
      delete[] end_interval;
      return 1;
    }
  
  wave = new double [window_size];
  set_array_to_value(wave,window_size,0); // important!!
  num_valid_events=0;
  // count how many events fall within the intervals
  for (int i =0; i < event_lines; i++)
    {
      start=events[i]-(window_size/2);
      end=start+window_size;
      for (int j = 0; j < interval_lines; j++)
	{
	  if (start>=start_interval[j]&&end<=end_interval[j])
	    {
	      num_valid_events++;
	    }
	}
    }
  
  if (num_valid_events==0)
    {
      cerr << prog_name << " : no valid event within the intervals\n";
      delete[] data_file_name;
      delete[] events;
      delete[] start_interval;
      delete[] end_interval;
      delete[] wave;
      return 1;
    }
  /*
    this code read chunk of max_samples_per_read at a time and then get the data for all events in that chunk
  */
  start_index_data=0;
  end_index_data=start_index_data+max_samples_per_read-1;
  
  // read the data from the channel to scan
  file_data = new short [max_samples_per_read];
  
  if (end_index_data>=gdf.num_samples_all_files)
    {
      end_index_data=gdf.num_samples_all_files-1;
    }
  if ((group_data_file_si_get_data_one_channel(&gdf,channel_to_scan,file_data, start_index_data,end_index_data))!=0)
    {
      fprintf(stderr,"%s, error reading from data file\n",argv[0]);
      return 1;
    }
    
  // fill the array with the data from the file
  for (int i =0; i < event_lines; i++)
    {
      if (with_s_opt==false)
	{
	  start=events[i]-(window_size/2); // event in the middle of window
	}
      else
	{
	  start=events[i]; // event at the beginning of window
	}
      end=start+window_size;
      
      // check if start and end are within the list of interval 
      is_within_interval=false;
      for (int j = 0; j < interval_lines; j++)
	{
	  if (start>=start_interval[j]&&end<=end_interval[j])
	    {
	      is_within_interval=true;
	      j=interval_lines;
	    }
	}
      if (is_within_interval)
	{
	  // check if that window is in the read data
	  if (end>end_index_data && end<gdf.num_samples_all_files)
	    {
	      start_index_data=start;
	      end_index_data=start_index_data+max_samples_per_read; // try to read as much as possible
	      if (end_index_data>=gdf.num_samples_all_files)
		{
		  end_index_data=gdf.num_samples_all_files-1;
		}
	      if (window_size>end_index_data-start_index_data)
		{
		  cerr << prog_name << " window_size > end_index_data-start_index_data \n";
		}
	      // need to read a bit more data
	      if ((group_data_file_si_get_data_one_channel(&gdf,channel_to_scan,file_data, start_index_data,end_index_data))!=0)
		{
		  fprintf(stderr,"%s, error reading from data file\n",argv[0]);
		  return 1;
		}
	      if (with_l_opt)
		{
		  band_pass_filter_one_channel_fftw(prog_name,file_data,end_index_data-start_index_data,
					       m,sampling_rate,low_band_pass,high_band_pass);
		}
	    }
	  if (start>=0&&start>=start_index_data&&end<gdf.num_samples_all_files&&end<=end_index_data&&is_within_interval==true)
	    {
	      for (int j = 0; j < window_size; j++)
		{
		  wave[j]=wave[j]+(double)file_data[start-start_index_data+j]/(double)num_valid_events;
		}
	    }
	}
    }

  // normalized the array so that average is 0
  if (with_n_opt)
    {
      normalized_mean_0(window_size,wave);
    }
  if (with_d_opt)
    {
      for(int i = 0; i < window_size; i++)
	{
	  wave[i]=wave[i]/divider_mv;
	}
    }
  if (with_m_opt)
    {
      normalize_from_0_to_1(prog_name,
			    wave,
			    window_size);
    }
  if(with_y_opt)
    {
      // interpolate the wave form to have a fix interval per datapoint
      int new_window_size=window_size_ms/interval_ms_per_data_point;
      double* new_wave = new double[new_window_size];
      double old_interval_ms_per_data_point=window_size_ms/(double)window_size;
      double new_time;
      double diff_before;
      double diff_after;
      double voltage_difference;
      double prop_diff;

      for(int i = 0; i < new_window_size;i++)
	{
	  new_time=i*interval_ms_per_data_point;
	  // find the time point before that in the old wave form
	  int j = 0;
	  while((j*old_interval_ms_per_data_point<new_time)&&(j< window_size))
	    j++;
	  if(j!=0&&j*old_interval_ms_per_data_point!=new_time)
	    j--;
	  
	  // find the time point after that in the old wave form
	  int h = window_size-1;
	  while((h*old_interval_ms_per_data_point>new_time)&&(h>0))
	    h--;
	  if(h!=window_size-1&&h*old_interval_ms_per_data_point!=new_time)
	  h++;

	  if(j==h)
	    {
	      new_wave[i]=wave[j];
	    }
	  else
	    {
	      // interpolate
	      voltage_difference=wave[j]-wave[h];
	      diff_before=new_time-j*old_interval_ms_per_data_point;
	      diff_after=h*old_interval_ms_per_data_point-new_time;
	      prop_diff=diff_before/(diff_before+diff_after);
	      new_wave[i]=wave[j]-(voltage_difference*prop_diff);
	    }
	}
      // reassigned wave so that it has the interpolated data in it, set window_size to new value
      delete[] wave;
      wave= new double[new_window_size];
      for(int i = 0 ; i < new_window_size; i++)
	wave[i]=new_wave[i];
      delete[] new_wave;
      window_size=new_window_size;
    }
  if (with_e_opt==false)
    {
      if (with_v_opt==false) // print the mean wave
	{
	  if (with_t_opt)
	    {
	      for(int i = 0; i < window_size; i++)
		{
		  time_ms=((double)window_size_ms/window_size)*i;
		  cout << time_ms << " " <<  wave[i] << '\n';
		}
	    }
	  else
	    {
	      for(int i = 0; i < window_size; i++)
		{
		  cout << wave[i] << '\n';
		}
	    }
	}
      if(with_v_opt==true) // print spike amplitude, spike duration and asymetry
	{
	  double baseline_proportion=.15; // proportion of window
	  double baseline; // mean of beginning of window
	  int baseline_size=(int)(window_size*baseline_proportion);
	  double trough;
	  int trough_index;
	  double amplitude;
	  double peak_amplitude_asymmetry; // from Sirota 2008 Mizuseki 2009 Neuron
	  double max;
	  double peak_from_baseline_pre;
	  double peak_from_baseline_post;
	  int index_peak_from_baseline_pre=0;
	  int index_peak_from_baseline_post=0;
	  double ms_peak_from_baseline_pre_to_trough;
	  double ms_peak_from_baseline_post_to_trough;


	  double threshold_amplitude_proportion = .25;
	  double threshold_amplitude;
	  int start_spike_index;
	  int end_spike_index;
	  
	  double spike_duration;
	  double first_half_duration;
	  double second_half_duration;
	  // calculate baseline
	  baseline=0;
	  baseline=mean(baseline_size,wave); // mean of the first 15% of the wave
	  
	  // get the lowest value in the wave form (trough)
	  trough=baseline;
	  for(int i = 0; i < window_size; i++)
	    {
	      if (wave[i]<trough)
		{
		  trough_index=i;
		  trough=wave[i];
		}
	    }
	  amplitude=baseline-trough; // example: 50-(-50)=100 
	  // to calculate the width of spike, need the to know the voltage at which we want to calculate width
	  threshold_amplitude=baseline-(amplitude*threshold_amplitude_proportion);
	  
	  // find the index of threshold before trough
	  int index = trough_index;
	  double interpolation_start = 0; // proportion of a bin to add if we interpolate to the threshold
	  double interpolation_end = 0;
	  while(index>0 && wave[index]<threshold_amplitude)
	    index--;
	  start_spike_index=index;
	  if(index>0)
	    {
	      interpolation_start= (wave[index]-threshold_amplitude)/(wave[index]-wave[index+1]); // proportion of a bin to add
	      interpolation_start=start_spike_index-interpolation_start;
	    }
	  // find the index of threshold after trough
	  index = trough_index;
	  while(index<window_size && wave[index]<threshold_amplitude)
	    index++;
	  end_spike_index=index;
	  if(index<window_size-1)
	    {
	      interpolation_end=(wave[index]-threshold_amplitude)/(wave[index]-wave[index-1]); // proportion of a bin to add
	      interpolation_end=end_spike_index-interpolation_end;
	    }

	  spike_duration=(interpolation_end-interpolation_start)*((double)window_size_ms/window_size);
	  first_half_duration=(trough_index-interpolation_start)*((double)window_size_ms/window_size);
	  second_half_duration=(interpolation_end-trough_index)*((double)window_size_ms/window_size);
	  	  

	  // calculate the peak amplitude asymmetry (a-b)/(|a|+|b|)
	  // a and b being peak_from_baseline_pre and peak_from_baseline_post
	  max=trough;
	  for (int i =0; i < trough_index;i++)
	    {
	      if(wave[i]>max)
		{
		  max=wave[i];
		  index_peak_from_baseline_pre=i;
		}
	    }
	  peak_from_baseline_pre=max-baseline;
	  max=trough;
	  for (int i = trough_index; i < window_size;i++)
	    {
	      if(wave[i]>max)
		{
		  max=wave[i];
		  index_peak_from_baseline_post=i;
		}
	    }
	  peak_from_baseline_post=max-baseline;

	  // time from trough to peak pre
	  // time from trough to peak post
	  ms_peak_from_baseline_pre_to_trough=(trough_index-index_peak_from_baseline_pre)*((double)window_size_ms/window_size);
	  ms_peak_from_baseline_post_to_trough=(index_peak_from_baseline_post-trough_index)*((double)window_size_ms/window_size);
	  peak_amplitude_asymmetry=(peak_from_baseline_pre-peak_from_baseline_post)/
	    (sqrt(peak_from_baseline_pre*peak_from_baseline_pre)+sqrt(peak_from_baseline_post*peak_from_baseline_post));
	  
	  cout << amplitude << " " << spike_duration << " " << first_half_duration << " " << second_half_duration << " " << peak_from_baseline_pre << " " << peak_from_baseline_post << " " << peak_amplitude_asymmetry << " " << ms_peak_from_baseline_pre_to_trough << " " << ms_peak_from_baseline_post_to_trough << '\n';
	}
    }
  if(with_e_opt==true)
    {
      cout << num_valid_events << '\n';
    }
  

  ////////////////// free memory /////////////////////////////
  clean_group_data_file_si(&gdf);
  delete[] data_file_name;
  delete[] events;
  delete[] start_interval;
  delete[] end_interval;
  delete[] wave;
  delete[] file_data;
  return 0;
}
