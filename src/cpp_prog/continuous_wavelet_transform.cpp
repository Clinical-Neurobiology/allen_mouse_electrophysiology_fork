/**************************************************************
Copyright (C) 2010 Kevin Allen
Source file: continous_wavelet_transform.cpp
Purpose: print a time-frequency analysis of signal

Arguments: raw_file.dat event_file num_channels channel_interest win_size_ms sampling_rate min_freq max_freq [-i interval_file][-f][-s][-w][-m][-t <num_time_points_per_ms>] [-r <num_freq_per_Hz>][-a][-p][-v<divisor>]

Compile:g++ -Wall -g -o continuous_wavelet_transform continuous_wavelet_transform.cpp  ../../lib/libelectro.a

Author:Kevin Allen
Date:21.11.2009
***************************************************************/
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <math.h>
#include <unistd.h> // gnu c library
#include "libelectro.h"
#include "../../config.h"
#include <cmath>

using namespace std;

int read_data_from_list_file(read_data_file& file,
			     int num_channels, int channel_no, int sampling_rate, // true for all the files
			     string* file_name, int* file_length, int* file_resofs, int num_files, //information about
			                                                                           // each file
			     short int* data, int start_index, int end_index, // to get the data
			     int last_file_index); // defined in read_data_file.cpp


/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  // parce the arguments from the command line
  int num_arg_needed=8; // required
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];
  string interval_file_name;
  bool with_i_opt=false; // flag to give a file with intervals to work on
  bool with_f_opt=false; // use many files instead of one
  bool with_s_opt=false; // to have the window start at the event time
  bool with_w_opt=false; // print a wavelet with a given frequency
  bool with_m_opt=false; // max numbers of events
  bool with_p_opt=false; // print the total power (sqrt(x*x))
  bool with_a_opt=false; // print the autocorrelation of map at each frequency
  bool with_v_opt=false; // get a divisor for the raw signal, to get the signal in uV for example
  double wavelet_standard_deviation=0.7; // one period at 1Hz, 
  double num_time_points_per_ms=1.0/2;
  double num_freq_per_Hz=1.0/2;
  double divisor_to_uv = 0; // to read from -v
  int wavelet_freq;
  int max_number_of_events_to_process;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "pat:r:m:fsi:w:d:v:")) != -1)
    {
      switch (opt)
	{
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
	case 's': // window start at event
	  {
	    with_s_opt=true;
	    break;
	  }
	case 'w': // print a wavelet
	  {
	    with_w_opt=true;
	    wavelet_freq=atoi(optarg);
	    break;
	  }
	case 'm': // set a maximum number of events to analyze
	  {
	    with_m_opt=true;
	    max_number_of_events_to_process=atoi(optarg);
	    break;
	  }
	case 'd': // adjust the wavelet standard deviation, give it in sec for a 1 Hz oscillation
	  {
	    wavelet_standard_deviation=atof(optarg);
	    break;
	  }
	case 't':
	  {
	    num_time_points_per_ms=atof(optarg);
	    break;
	  }
	case 'r':
	  {
	    num_freq_per_Hz=atof(optarg);
	    break;
	  }
	case 'a':
	  {
	    with_a_opt=true; // print autocorrelation of map at each frequency
	    break;
	  }
	case 'p':
	  {
	    with_p_opt=true; // print the absolute value instead of raw convolution 
	    break;
	  }
	case 'v': // divide the raw signal by this value
	  {
	    with_v_opt=true;
	    divisor_to_uv=atof(optarg);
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
	   << " file.dat file.event num_channels channels_interest win_size_in_ms sampling_rate min_freq max_freq [-f][-i][-s]\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404_01.dat jc24-1404_01.event 25 1 200 20000 5 100" << '\n';
      cerr << '\n';
      cerr <<"file.dat is a typical dat file\n"
	   <<"file.events is a list of time stamps for events one per line\n"
	   <<"channel of interest index starts at 0\n\n";
      cerr <<"Option -i, then give the name of a file containing intervals\n";
      cerr <<"Option -s, the window will start at the event time\n";
      cerr <<"Option -f, give a list of dat file instead of dat file as 1 arg\n";
      cerr <<"Option -w, print a wavelet of a given frequency\n";
      cerr <<"Option -m, set a maximum of events to process\n";
      cerr <<"Option -t, give the number of time points per ms (double)\n";
      cerr <<"Option -r, give the number of frequencies per Hz (double)\n";
      cerr <<"Option -d, give the standard deviation of wavelet in period\n";
      cerr <<"Option -a, print the autocorrelation of convolution at each frequency\n";
      cerr <<"Option -p, print the absolute power instead of raw convolution, which has pos and neg data\n";
      cerr <<"Option -v, divide the raw signal by the factor given\n";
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
  int* data_file_length;
  int* data_file_resofs;
  int data_file_lines;
  int num_samples_all_files;
  short int* file_data;
  short int* pointer_event_data;
  double* data_to_fft;
  string event_file_name =  argv[optind+1];
  int num_channels;
  int channel_to_scan;
  int window_size_ms; // in ms
  int sampling_rate;
  int start;
  int end;
  int min_freq;
  int max_freq;
  sscanf(argv[optind+2], "%d", &num_channels);
  sscanf(argv[optind+3], "%d", &channel_to_scan);
  sscanf(argv[optind+4], "%d", &window_size_ms);
  sscanf(argv[optind+5], "%d", &sampling_rate);
  sscanf(argv[optind+6], "%d", &min_freq);
  sscanf(argv[optind+7], "%d", &max_freq);
  // to get oscillation data form the files
  int* events; // store the values from the oscillation file
  int event_lines = 0;
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int interval_lines;
  bool is_within_interval; // true if is within the interval list
  double* map;
  double* wavelet;
  double* one_wavelet;
  double* convoluted_data;
  double* autocorr;
  int num_freq_points; // number of frequencies in map
  int num_time_points; // number of time point in map
  int map_size; // output map
  int window_size; 
  int wavelet_family_size;
  int zero_padding_size;
                                      // will be divided by frequency to give the std of each wavelet
  int size_for_fft;
  int num_valid_events;
  int start_index_data;
  int end_index_data;
  int last_file_index;
  int max_samples_per_read=2000000;
  int num_events_processed=0;
  int index_map;
  int index_conv;
  double conv;
    
  // check validity of arg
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
  if (window_size_ms <= 0)
    {
      cerr << prog_name << ", window_size_ms is <= 0: " << window_size_ms << '\n';
      return(1);
    }

  if (with_w_opt) // to print the wavelet
    {
      if (wavelet_freq<min_freq|| wavelet_freq>max_freq)
	{
	  cerr << prog_name << ", wavelet_frequency should be between " << min_freq << " and " << max_freq << '\n';
	  return (1);
	}
    }
  if (min_freq <= 0)
    {
      cerr << prog_name << ", min_freq should be larger than 0\n";
      return (1);
    }
  if (min_freq >= max_freq)
    {
      cerr << prog_name << ", min_freq is larger than max_freq\n";
      return (1);
    }
  if (with_m_opt)
    {
      if (max_number_of_events_to_process<0)
	{
	  cerr << prog_name << ", max_number_of_events_to_process should be positive\n";
	  return (1);
	}
    }
  if (with_a_opt==true&&with_w_opt==true)
    {
      cerr << prog_name << ", can't use a and w opt simultaneously\n";
      return (1);
    }
  if (with_a_opt==true&&with_p_opt==true)
    {
      cerr << prog_name << ", can't use a and p opt simultaneously\n";
      return (1);
    }
  if (with_v_opt == true && divisor_to_uv==0) 
    {
      cerr  << prog_name << ", number given with -v option should not be 0\n";
      return (1);
    }
  //////////////////////////////////
  /// read the file from argv 1 ////
  //////////////////////////////////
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
  // get the length of each data file
  data_file_length = new int [data_file_lines];
  data_file_resofs = new int [data_file_lines];
  num_samples_all_files=0;
  // create object to read from data files, define in read_data_file.h, which is included in file_function.h
  read_data_file data_file(data_file_name[0],num_channels,sampling_rate);
  for (int i = 0; i < data_file_lines; i++)
    {
      data_file.set_file_parameters(data_file_name[i],num_channels,sampling_rate);
      data_file_length[i]=data_file.get_num_samples_in_file();
      if (data_file_length[i]==0)
	{
	  cerr << prog_name << " file length = 0 for " << data_file_name[i] << "\n";
	  delete[] data_file_length;
	  delete[] data_file_resofs;
	  delete[] data_file_name;
	  return 1;
	}
      if (i==0)
	{
	  data_file_resofs[i]=0;
	}
      else
	{
	  data_file_resofs[i]=data_file_resofs[i-1]+data_file_length[i-1];
	}
      num_samples_all_files=num_samples_all_files+data_file_length[i];
    }
  
  // read the event file
  if(! file_length(prog_name,event_file_name,event_lines))
    {
      return 1;
    }
  // get the data in the array res_data
  events = new  int[event_lines];
  if(! read_one_column_file(prog_name, event_file_name, events, event_lines))
    {
      delete[] data_file_length;
      delete[] data_file_resofs;
      delete[] data_file_name;
      delete[] events;
      return 1;
    }
  // make sure the events sorted chronologically
  if(!  check_data_chronology(prog_name,events, event_lines))
    {
      delete[] data_file_length;
      delete[] data_file_resofs;
      delete[] data_file_name;
      delete[] events;
      return 1;
    }
  
  /////////////////////////////////////////////////
  //////////////// read the interval file//////////
  /////////////////////////////////////////////////
  if(with_i_opt==true)
    {
      if(! file_length(prog_name,interval_file_name, interval_lines))
	{
	  delete[] data_file_length;
	  delete[] data_file_resofs;
	  delete[] data_file_name;
	  delete[] events;
	  return 1;
	}
      // get the data in the array res_data
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
	{
	  delete[] data_file_length;
	  delete[] data_file_resofs;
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
      end_interval[0] = num_samples_all_files; // get the largest res value and add 1 to analys all spikes
    }
  
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,interval_lines,start_interval,end_interval))
    {
      delete[] data_file_length;
      delete[] data_file_resofs;
      delete[] data_file_name;
      delete[] events;
      delete[] start_interval;
      delete[] end_interval;
      return 1;
    }
  
  /// 
  /// calculate size of map for output 
  ///
  num_time_points=(int)(window_size_ms*num_time_points_per_ms); 
  num_freq_points=(int)((max_freq-min_freq+1)*num_freq_per_Hz);
  map_size=num_time_points*num_freq_points; // output map
  map = new double [map_size];
  set_array_to_value(map,map_size,0); // important!!

  ///
  /// calculate the size of the wavelets and segment of data
  /// 
  window_size=window_size_ms*sampling_rate/1000;// number of data points from the data to analyse
  size_for_fft=2; // see 644 in NR to understand why we need that padding, assume that after 3SD, the
                  // wavelet has not much effect,as it tend to get closer to 0
  while(size_for_fft<window_size+(wavelet_standard_deviation*3/min_freq*sampling_rate))
    {
      size_for_fft=size_for_fft*2;
    }
  wavelet_family_size=size_for_fft*num_freq_points; // one per diff frequency
  zero_padding_size=(size_for_fft-window_size)/2;
  wavelet = new double [wavelet_family_size];
  data_to_fft = new double [size_for_fft];
  convoluted_data = new double [size_for_fft];
  set_array_to_value(convoluted_data,size_for_fft,0);
  set_array_to_value(data_to_fft,size_for_fft,0);
  if (! make_moralet_wavelet_family(prog_name,
				    min_freq, // one wavelet per Hz
				    max_freq,
				    num_freq_per_Hz,
				    size_for_fft, // length of the wavelet
				    sampling_rate,
				    wavelet_standard_deviation, // at 1 Hz
				    wavelet, // pointer to data
				    wavelet_family_size, // size of the family
				    true))// arrange the wavelet for fft
    {
      cerr << prog_name << ", problem making the moralet_wavelet_familiy\n";
      delete[] data_file_length;
      delete[] data_file_resofs;
      delete[] data_file_name;
      delete[] events;
      delete[] start_interval;
      delete[] end_interval;
      delete[] map;
      delete[] wavelet;
      delete[] data_to_fft;
      delete[] convoluted_data;
      return 1;
    }
  if (with_w_opt)
    { // print one wavelet and then exit
      one_wavelet=wavelet+size_for_fft*(int)((wavelet_freq-min_freq)*num_freq_per_Hz);
      for (int i=0; i < size_for_fft;i++)
	{
	  cout << one_wavelet[i] << '\n';
	}
      delete[] data_file_length;
      delete[] data_file_resofs;
      delete[] data_file_name;
      delete[] events;
      delete[] start_interval;
      delete[] end_interval;
      delete[] map;
      delete[] wavelet;
      delete[] data_to_fft;
      delete[] convoluted_data;
      return 0;
    }
  
  num_valid_events=0;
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
  
  if (with_m_opt)
    {
      if (num_valid_events> max_number_of_events_to_process)
	{
	  num_valid_events=max_number_of_events_to_process;
	}
    }

  start_index_data=0;
  end_index_data=start_index_data+max_samples_per_read-1;
  last_file_index=0;
  // read the data from the channel to scan
  file_data = new short [max_samples_per_read];
  data_file.set_file_parameters(data_file_name[0],num_channels,sampling_rate);
  if (end_index_data>=num_samples_all_files)
    {
      end_index_data=num_samples_all_files-1;
    }
  last_file_index=read_data_from_list_file(data_file,num_channels,channel_to_scan,sampling_rate,data_file_name,
					   data_file_length,data_file_resofs,data_file_lines,
					   file_data,start_index_data,end_index_data,last_file_index);
  if(with_v_opt==true)
    { // divide the raw signal by factor given as option
      for (int i = 0 ; i < end_index_data-start_index_data;i++)
	{
	  file_data[i]=file_data[i]/divisor_to_uv;
	}
    }
  // fill the array with the data from the file
  for (int i =0; i < event_lines ; i++)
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
	  if (end>end_index_data && end< num_samples_all_files)
	    {
	      start_index_data=start;
	      end_index_data=start_index_data+max_samples_per_read; // try to read as much as possible
	      if (end_index_data>=num_samples_all_files)
		{
		  end_index_data=num_samples_all_files-1;
		}
	      if (window_size>end_index_data-start_index_data)
		{
		  cerr << prog_name << " window_size > end_index_data-start_index_data \n";
		}
	      // need to read a bit more data
	      read_data_from_list_file(data_file,num_channels,channel_to_scan,sampling_rate,data_file_name,
				       data_file_length,data_file_resofs,data_file_lines,
				       file_data,start_index_data,end_index_data,last_file_index);
	        if(with_v_opt==true)
		  { // divide the raw signal by factor given as option
		    for (int i = 0 ; i < end_index_data-start_index_data;i++)
		      {
			file_data[i]=file_data[i]/divisor_to_uv;
		      }
		  }
	    }
	  if (start>=0&&start>=start_index_data&&end<num_samples_all_files&&end<=end_index_data&&is_within_interval==true)
	    {
	      // do the continous_wavelet_transofrm
	      pointer_event_data=file_data+start-start_index_data;
	      
	      /*
		int random_phase=(rand()%(31416*2))/20000;
	      for (int k = 0 ; k < window_size; k++)
	      	{
		  // theta + 35 hz synch
		  
		  if ((100*sin(k* 3.1416*2/20000*8)>75))
		    {
		      pointer_event_data[k]=(short)(100*sin(k* 3.1416*2/20000*8) + 50*sin(k* 3.1416*2/20000*32));
		    }
		  else
		    {
		      pointer_event_data[k]=pointer_event_data[k]=(short)(100*sin(k* 3.1416*2/20000*8));
		    }
		    
		  
		  // theta + 35 hz asynch
		  //pointer_event_data[k]=(short)(100*sin(k* 3.1416*2/20000*8) + 50*sin(k* 3.1416*2/20000*32+random_phase));
		  // theta only
		  //pointer_event_data[k]=(short)(100*sin(k* 3.1416*2/20000*8));

		  // 35 hz only at random phase
		  //		  pointer_event_data[k]=(short)(50*sin((k*3.1416*2/20000*32)+random_phase));
		  // 35 hz only at constand phase
		  //pointer_event_data[k]=(short)(50*sin(k*3.1416*2/20000*32));
		  }
	      */
	      for (int f = 0; f < num_freq_points; f++) // loop for all frequencies
		{
		  // get the right wavelet
		  one_wavelet=wavelet+size_for_fft*f;
		  
		  // copy the event data into a vector for fft
		  // data_to_fft has been set to 0 once, just copy valid data at beginning of array
		  // see NR page644
		  for (int j = 0 ; j < window_size; j++)
		    {
		      data_to_fft[j]=pointer_event_data[j];
		    }
		  convolution(data_to_fft,one_wavelet,size_for_fft,1,convoluted_data);
		  
		  //for (int j = 0; j < size_for_fft; j++)
		  //{
		  //   cout << convoluted_data[j] << '\n';
		  //}		    
		  //return 1;

		  // copy the processed data into the map
		  for (int j = 0; j < num_time_points; j++)
		    {
		      index_map=j*num_freq_points+f;
		      index_conv=j*(int)(sampling_rate/1000/num_time_points_per_ms);
		      if(with_p_opt)
			{conv=sqrt(convoluted_data[index_conv]*convoluted_data[index_conv]);}
		      else
			{conv=convoluted_data[index_conv];}
		      map[index_map]=map[index_map]+conv/num_valid_events;
		    }
		}
	      num_events_processed++;
	      if (with_m_opt)
		{
		  if ( num_events_processed >= max_number_of_events_to_process)
		    {
		      i=event_lines;
		    }
		}
	    }
	}
    }
    
  if (with_a_opt==false)
    {
      for (int f = 0; f < num_freq_points; f++) // loop for all frequencies
	{
	  for (int d = 0 ; d < num_time_points; d++) // displacement of wavelet
	    {
	      cout << d << " " << f << " " << map[d*num_freq_points+f] << '\n';
	    }
	}
    }
  if (with_a_opt==true)
    {
      // array to store autocorrelation
      int auto_size = num_time_points*2+1;
      double freq;
      autocorr = new double [auto_size];
      // put the convolution for one frequency into an array
      for (int f = 0; f <num_freq_points; f++) // loop for all frequencies
	 {
	   freq = min_freq+(f/num_freq_per_Hz);
	   for (int d = 0 ; d < num_time_points; d++)
	     {
	       convoluted_data[d]=map[d*num_freq_points+f];
	     }
	   autocorrelation_array(prog_name,num_time_points,convoluted_data,auto_size,autocorr,10);
	   cout << freq << " " << sum_of_absolute(prog_name,autocorr,auto_size,-2) << "\n";
	 }
       
      // make the autocorrelation of convolution signal at each frequency
      // if there are some constant phase locking, then we should
      // have an oscillating function at the signal frequency
      // can be checked by doing the mean of value at time 0, -1 period, +1 period
      // then calculating the mean at -1/2 period, 1/2 period
      // then difference between the first and second mean
      delete[] autocorr;
    }
  ////////////////// free memory /////////////////////////////
  delete[] data_file_length;
  delete[] data_file_resofs;
  delete[] data_file_name;
  delete[] events;
  delete[] start_interval;
  delete[] end_interval;
  delete[] map;
  delete[] file_data;
  delete[] wavelet;
  delete[] data_to_fft;
  delete[] convoluted_data;
  return 0;
}
