/**************************************************************
Copyright (C) 2012 Kevin Allen
Source file: spike_wave_form_during_stimulation.cpp
Purpose: Assess the possible difference in spike wave form outside and inside intervals (possibly laser stimulation intervals).
               -> print the mean wave form inside or outside the intervals
               -> print the probability that the spikes inside the intervals are from the same population as those within

Steps: 1) Get the mean spike wave form outside the intervals.
           2) Calculate how many spikes there are inside intervals.
           3) Get the mean spike wave form inside the intervals.
           4) Calculate the difference between mean wave form inside and outside intervals
           5.1) Do shuffling: select random sample of spikes from outside the intervals, 
           5.2) Get the mean wave, then get the mean difference with the population mean
           5.3) Compare the distribution of mean difference during shuffling with that observed between population mean and mean within intervals 

To speed up things, the program will read the entire recording on the list of channel given and store that in memory
That could potentially be very large, but then one can just use a list of pointer to the spikes and no need to copy the spikes for
calculation.
           
Author:Kevin Allen
Date:30.05.2012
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
  int num_arg_needed=9; // required
  int non_opt_arguments; // given by the user
  char *prog_name=argv[0];
  double low_band_pass;
  double high_band_pass;
  double divider_mv; // to divide the data points to get mv instead of arbitrary scale
  string interval_file_name;
  int num_shufflings=500;
  bool with_w_opt=false; // print spike wave form
  bool with_n_opt=false; // flag to normalized the mean to 0
  bool with_m_opt=false; // to normalized from 0 to 1
  bool with_i_opt=false; // to normalized from 0 to 1
  bool with_l_opt=false; // lower limit of band pass filtering
  bool with_h_opt=false; // higher limit of band pass filtering
  bool with_f_opt=false; // use many files instead of one
  bool with_t_opt=false; // output will be "time value"
  bool with_d_opt=false; // divide the ouput by a number to get mv scale
  bool with_s_opt=false;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "wnml:h:fi:td:s:")) != -1)
    {
      switch (opt)
	{
	case 'w': // print spike wave form
	  {
	    with_w_opt=true;
	    break;
	  }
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
	case 'd': // divide to micro volt
	  {
	    with_d_opt=true;
	    divider_mv=atof(optarg);
	    break;
	  }
	case 's': // divide to micro volt
	  {
	    with_s_opt=true;
	    num_shufflings=atoi(optarg);
	    break;
	  }
	case 't': // pritn the time value output
	  {
	    with_t_opt=true;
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
      cerr << "assess differences in spike wave form between spikes inside and outside intervals for a list of cells\n";
      cerr << "Usage for " << prog_name << " is \n";
      cerr << prog_name    // wnml:h:fi:td:c:
	   << " file.res file.clu file.dat file.intervals file.channel.list num_channels file.cells win_size_in_ms sampling_rate [-w][-n][-m][-f][-i interval_file][-l lowfreq] [-h highfreq][-t][-d][-s]\n";
      cerr <<"Here is an example: "<< prog_name << " ka000.res.1 ka000.clu.1 fka000_01.dat laser.interval.file tetrode.channel.list 33 cell_list 200 20000" << '\n';
      cerr << '\n' << "note that this program work one tetrode at a time using the clu and res files relative to each tetrode\n";
      cerr <<"file.intervals are the intervals for which the spikes are compare to other spikes\n"
	   <<"channel.list is a list of channels representing a tetrode\n\n";
      cerr <<"Option -w, will output the mean wave form within and outside intervals\n";
      cerr <<"Option -i, then give the name of a file containing intervals, analysis will be limited to these intervals\n";
      cerr <<"Option -n, normalized the output so that the mean is 0, remove dc shift\n";
      cerr <<"Option -m, normalized the output so that min = 0 and max = 1\n";
      cerr <<"Option -l -h, give the low and high limit of band pass filtering if needed\n";
      cerr <<"Option -f, change the first argument from the name of a dat file to the name of a file containing a list of dat files.\n" ;
      cerr <<"Option -t, will output time_in_ms value\n";
      cerr <<"Option -t, set the number of shufflings performed\n";
      cerr <<"Option -d, give a number by which to divide the output to optain the wanted scale (e.g. mV)\n";
      cerr <<"Option -f, works with a list of dat files\n";
      cerr << "output: mean\n\n";
      cerr << "you gave " << non_opt_arguments << " arg and it needs " << num_arg_needed << "\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }

  // get the required, non-option arguments
  string res_file_name = argv[optind];
  string clu_file_name= argv[optind+1];
  string dat_file_name= argv[optind+2];
  string laser_interval_file_name=argv[optind+3];
  string wire_file_name= argv[optind+4];
  int num_channels;
  sscanf(argv[optind+5], "%d", &num_channels);
  string cells_file_name=argv[optind+6];
  int window_size_ms; // in ms
  sscanf(argv[optind+7], "%d", &window_size_ms);  
  int sampling_rate;
  sscanf(argv[optind+8], "%d", &sampling_rate);
  
  int *res;
  int *clu;
  string* dat_file_names;
  int *start_laser_interval;
  int *end_laser_interval;
  int *wire;
  int *cells;
  int res_lines=0;
  int clu_lines=0;
  int dat_file_lines=0;
  int laser_interval_lines=0;
  int wire_lines=0;
  int cells_lines=0;
  int num_cells=0;

  int data_file_lines; // to know how many files
  struct group_data_file_si gdf; // represent a group of data file
  short int** data; // 2d array for the raw data
  
  int window_size; // in res
  double time_ms; // for output
  window_size=window_size_ms*sampling_rate/1000;
  
  
  
  int m=32768; // for fft
  int* start_interval; // for the -i option
  int* end_interval;
  int* start_interval_index;
  int* end_interval_index;
  int interval_lines;
    
  double* mean_wave_form_without;
  int num_spikes_without;
  double* mean_wave_form_within;
  int num_spikes_within;
  double difference_between_within_and_without;
  double* shuffled_differences;



  // check for the validity of the arguments given

  if (sampling_rate<=0)
    {
      cerr << prog_name << ": sampling_rate should be larger than 0 but is " << sampling_rate << "\n";
      return(1);
    }
  if ( 0 != window_size % 2)
    {
      cerr << prog_name << ", window_size_ms*sampling_rate/1000 is not an even number:" << window_size << '\n';
      window_size=window_size+1;
      cerr << "adjusted to higher even value: " << window_size << '\n';
    }
  if (num_channels < 1)
    {
      cerr << prog_name << ", num_channels is < 1: " << num_channels << '\n';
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
      cerr << "do you know what you are doing!\n";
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
  /////////////////////////////////////////////////
  /// prepare the dat files        ////
  /////////////////////////////////////////////////
  if (with_f_opt==true) // argv 1 is a file with a list of file name in it
    {
      // read the file and get the data file names
      if(! file_length(prog_name,dat_file_name,dat_file_lines))
  	{
  	  return 1;
  	}
      dat_file_names = new string [dat_file_lines];
      if(! read_one_column_file(prog_name, dat_file_name, dat_file_names,data_file_lines))
  	{
  	  delete[] dat_file_names;
  	  return 1;
  	}
    }
  else // argv 1 is the data file
    {
      dat_file_lines=1;
      dat_file_names = new string [dat_file_lines];
      dat_file_names[0]=dat_file_name;
    }

  // initialize the group of files to get the raw data from
  if(init_group_data_file_si(&gdf,dat_file_names,dat_file_lines,num_channels)!=0)
    {
      delete[] dat_file_names;
      return 1;
    }

  /////////////////////////////////////////////
 //////////////// read the res file//////////
 /////////////////////////////////////////////
  if(! file_length(prog_name,res_file_name, res_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      return 1;
    }
  res = new int [res_lines];
  if(! read_one_column_file(prog_name, res_file_name, res, res_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      return 1;
    }
  ////////////////////////////////////////////
  //////////////// read the clu file//////////
  ////////////////////////////////////////////
  if(! file_length(prog_name, clu_file_name, clu_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      return 1;
    }
  clu = new int[clu_lines-1];
  if(! read_clu_file(prog_name, clu_file_name, clu, clu_lines, num_cells))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      return 1;
    }
  ////////////////  check for length of clu and res files ///////////////
  if (res_lines != clu_lines -1)
    {
      cerr <<prog_name <<": problem with the length of " 
	   << res_file_name << " and " << clu_file_name <<'\n';
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      return 1;
    }

  
  /////////////////////////////////////////////////
  //////////////// read the interval file//////////
  /////////////////////////////////////////////////
  if(with_i_opt==true)
    {
      if(! file_length(prog_name,interval_file_name, interval_lines))
  	{
	  clean_group_data_file_si(&gdf);
	  delete[] dat_file_names;
	  delete[] res;
	  delete[] clu;
	  return 1;
  	}
      // get the data in the array res_data
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
  	{
	  clean_group_data_file_si(&gdf);
	  delete[] dat_file_names;
	  delete[] res;
	  delete[] clu;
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
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      return 1;
    }
  
  // get the res index for each interval
  start_interval_index = new int [interval_lines];
  end_interval_index = new int [interval_lines];
  if(! res_index_for_intervals(prog_name, interval_lines,start_interval, end_interval, res_lines, res, start_interval_index, end_interval_index))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      return 1;
    }
  
  // set the values in the clu file that are outside intervals to -1, so will not be considered
  // this way, no need to care about the -i option intervals below
  set_res_outside_interval_to_minus_one(interval_lines,
					start_interval_index,
					end_interval_index,
					res_lines,
					clu);
    
  
  ///////////////////////////////////////////////////////////
  // read the stimulation intervals file ///
  ///////////////////////////////////////////////////////////
  if(! file_length(prog_name,laser_interval_file_name, laser_interval_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      return 1;
    }
  // get the data in the array res_data
  start_laser_interval = new  int[laser_interval_lines];
  end_laser_interval = new int [laser_interval_lines];
  if(! read_two_columns_file(prog_name, laser_interval_file_name, start_laser_interval, end_laser_interval, laser_interval_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      return 1;
    }
  
   
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,laser_interval_lines,start_laser_interval,end_laser_interval))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      return 1;
    }
  

  ///////////////////////////////////
  // read the wire list  //
  ///////////////////////////////////
  if(! file_length(prog_name,wire_file_name, wire_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      return 1;
    }
  wire = new int [wire_lines];
  if(! read_one_column_file(prog_name, wire_file_name, wire, wire_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      delete[] wire;
      return 1;
    }
  ///////////////////////////////////
  // read the cells list  //
  ///////////////////////////////////
  if(! file_length(prog_name,cells_file_name, cells_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      delete[] wire;
      return 1;
    }
  cells = new int [cells_lines];
  if(! read_one_column_file(prog_name, cells_file_name, cells, cells_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      delete[] wire;
      delete[] cells;
      return 1;
    }
    
 

  // set the spikes as within or outside the laser intervals
  // do it for all the cells once so that it does not have to be check for each shuffling
















  
  // wave = new double [window_size];
  // set_array_to_value(wave,window_size,0); // important!!
  // num_valid_events=0;
  // // count how many events fall within the intervals
  // for (int i =0; i < event_lines; i++)
  //   {
  //     start=events[i]-(window_size/2);
  //     end=start+window_size;
  //     for (int j = 0; j < interval_lines; j++)
  // 	{
  // 	  if (start>=start_interval[j]&&end<=end_interval[j])
  // 	    {
  // 	      num_valid_events++;
  // 	    }
  // 	}
  //   }
  
  // if (num_valid_events==0)
  //   {
  //     cerr << prog_name << " : no valid event within the intervals\n";
  //     delete[] data_file_name;
  //     delete[] events;
  //     delete[] start_interval;
  //     delete[] end_interval;
  //     delete[] wave;
  //     return 1;
  //   }
  // /*
  //   this code read chunk of max_samples_per_read at a time and then get the data for all events in that chunk
  // */
  // start_index_data=0;
  // end_index_data=start_index_data+max_samples_per_read-1;
  
  // // read the data from the channel to scan
  // file_data = new short [max_samples_per_read];
  
  // if (end_index_data>=gdf.num_samples_all_files)
  //   {
  //     end_index_data=gdf.num_samples_all_files-1;
  //   }
  // if ((group_data_file_si_get_data_one_channel(&gdf,channel_to_scan,file_data, start_index_data,end_index_data))!=0)
  //   {
  //     fprintf(stderr,"%s, error reading from data file\n",argv[0]);
  //     return 1;
  //   }
    
  // // fill the array with the data from the file
  // for (int i =0; i < event_lines; i++)
  //   {
  //     if (with_s_opt==false)
  // 	{
  // 	  start=events[i]-(window_size/2); // event in the middle of window
  // 	}
  //     else
  // 	{
  // 	  start=events[i]; // event at the beginning of window
  // 	}
  //     end=start+window_size;
      
  //     // check if start and end are within the list of interval 
  //     is_within_interval=false;
  //     for (int j = 0; j < interval_lines; j++)
  // 	{
  // 	  if (start>=start_interval[j]&&end<=end_interval[j])
  // 	    {
  // 	      is_within_interval=true;
  // 	      j=interval_lines;
  // 	    }
  // 	}
  //     if (is_within_interval)
  // 	{
  // 	  // check if that window is in the read data
  // 	  if (end>end_index_data && end<gdf.num_samples_all_files)
  // 	    {
  // 	      start_index_data=start;
  // 	      end_index_data=start_index_data+max_samples_per_read; // try to read as much as possible
  // 	      if (end_index_data>=gdf.num_samples_all_files)
  // 		{
  // 		  end_index_data=gdf.num_samples_all_files-1;
  // 		}
  // 	      if (window_size>end_index_data-start_index_data)
  // 		{
  // 		  cerr << prog_name << " window_size > end_index_data-start_index_data \n";
  // 		}
  // 	      // need to read a bit more data
  // 	      if ((group_data_file_si_get_data_one_channel(&gdf,channel_to_scan,file_data, start_index_data,end_index_data))!=0)
  // 		{
  // 		  fprintf(stderr,"%s, error reading from data file\n",argv[0]);
  // 		  return 1;
  // 		}
  // 	      if (with_l_opt)
  // 		{
  // 		  band_pass_filter_one_channel_fftw(prog_name,file_data,end_index_data-start_index_data,
  // 					       m,sampling_rate,low_band_pass,high_band_pass);
  // 		}
  // 	    }
  // 	  if (start>=0&&start>=start_index_data&&end<gdf.num_samples_all_files&&end<=end_index_data&&is_within_interval==true)
  // 	    {
  // 	      for (int j = 0; j < window_size; j++)
  // 		{
  // 		  wave[j]=wave[j]+(double)file_data[start-start_index_data+j]/(double)num_valid_events;
  // 		}
  // 	    }
  // 	}
  //   }

  // // normalized the array so that average is 0
  // if (with_n_opt)
  //   {
  //     normalized_mean_0(window_size,wave);
  //   }
  // if (with_d_opt)
  //   {
  //     for(int i = 0; i < window_size; i++)
  // 	{
  // 	  wave[i]=wave[i]/divider_mv;
  // 	}
  //   }
  // if (with_m_opt)
  //   {
  //     normalize_from_0_to_1(prog_name,
  // 			    wave,
  // 			    window_size);
  //   }
  // if (with_e_opt==false)
  //   {
  //     if (with_v_opt==false) // print the mean wave
  // 	{
  // 	  if (with_t_opt)
  // 	    {
  // 	      for(int i = 0; i < window_size; i++)
  // 		{
  // 		  time_ms=((double)window_size_ms/window_size)*i;
  // 		  cout << time_ms << " " <<  wave[i] << '\n';
  // 		}
  // 	    }
  // 	  else
  // 	    {
  // 	      for(int i = 0; i < window_size; i++)
  // 		{
  // 		  cout << wave[i] << '\n';
  // 		}
  // 	    }
  // 	}
  //     if(with_v_opt==true) // print spike amplitude and spike duration 
  // 	{
  // 	  double baseline_proportion=.15; // proportion of window
  // 	  double baseline; // mean of beginning of window
  // 	  int baseline_size=(int)(window_size*baseline_proportion);
  // 	  double trough;
  // 	  int trough_index;
  // 	  double amplitude;
  // 	  double peak_amplitude_asymmetry; // from Sirota 2008 Mizuseki 2009 Neuron
  // 	  double max;
  // 	  double peak_from_baseline_pre;
  // 	  double peak_from_baseline_post;
	  
  // 	  double threshold_amplitude_proportion = .25;
  // 	  double threshold_amplitude;
  // 	  int start_spike_index;
  // 	  int end_spike_index;
	  
  // 	  double spike_duration;
  // 	  double first_half_duration;
  // 	  double second_half_duration;
  // 	  // calculate baseline
  // 	  baseline=0;
  // 	  baseline=mean(baseline_size,wave);
	  
  // 	  // get the lowest value in the wave form (trough)
  // 	  trough=baseline;
  // 	  for(int i = 0; i < window_size; i++)
  // 	    {
  // 	      if (wave[i]<trough)
  // 		{
  // 		  trough_index=i;
  // 		  trough=wave[i];
  // 		}
  // 	    }
  // 	  amplitude=0-trough+baseline;
  // 	  // to calculate the width of spike, need the to know the voltage at which we want to calculate width
  // 	  threshold_amplitude=baseline-(amplitude*threshold_amplitude_proportion);
	  
  // 	  // find the index of threshold before trough
  // 	  int index = trough_index;
  // 	  while(index>0 && wave[index]<threshold_amplitude)
  // 	    index--;
  // 	  start_spike_index=index;
	  
  // 	  // find the index of threshold after trough
  // 	  index = trough_index;
  // 	  while(index<window_size && wave[index]<threshold_amplitude)
  // 	    index++;
  // 	  end_spike_index=index;
	  
  // 	  spike_duration=(end_spike_index-start_spike_index)*((double)window_size_ms/window_size);
  // 	  first_half_duration=(trough_index-start_spike_index)*((double)window_size_ms/window_size);
  // 	  second_half_duration=(end_spike_index-trough_index)*((double)window_size_ms/window_size);
	  
  // 	  // calculate the peak amplitude asymmetry (a-b)/(a+b)
  // 	  // a and b being peak_from_baseline_pre and peak_from_baseline_post
  // 	  max=trough;
  // 	  for (int i =0; i < trough_index;i++)
  // 	    {
  // 	      if(wave[i]>max)
  // 		{
  // 		  max=wave[i];
  // 		}
  // 	    }
  // 	  peak_from_baseline_pre=max-baseline;
  // 	  max=trough;
  // 	  for (int i = trough_index; i < window_size;i++)
  // 	    {
  // 	      if(wave[i]>max)
  // 		{
  // 		  max=wave[i];
  // 		}
  // 	    }
  // 	  peak_from_baseline_post=max-baseline;
  // 	  peak_amplitude_asymmetry=(peak_from_baseline_pre-peak_from_baseline_post)/(peak_from_baseline_pre+peak_from_baseline_post);
	  
  // 	  cout << amplitude << " " << spike_duration << " " << first_half_duration << " " << second_half_duration << " " << peak_from_baseline_pre << " " << peak_from_baseline_post << " " << peak_amplitude_asymmetry << '\n';
  // 	}
  //   }
  // if(with_e_opt==true)
  //   {
  //     cout << num_valid_events << '\n';
  //   }
  

  // ////////////////// free memory /////////////////////////////
    clean_group_data_file_si(&gdf);
  delete[] dat_file_names;
  delete[] res;
  delete[] clu;
  delete[] start_interval;
  delete[] end_interval;
  delete[] start_laser_interval;
    delete[] end_laser_interval;
    delete[] start_interval_index;
    delete[] end_interval_index;
  delete[] wire;
  delete[] cells;
  return 0;
}
