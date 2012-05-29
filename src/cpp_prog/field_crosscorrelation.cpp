/*****************************************************************************
Copyright (C) 2010 Kevin Allen
field_crosscorrelation.cpp
Purpose: output the crosscorrelation of the signal from 2 channels in a dat file
         The filtering is from Numerical Recipes
         The program read a segment of data from the 2 channels, then shift the second backward and forward
         After this shift, a correlation from the two signals is performed
         The output is via std:cout and is in this format "shift r"
         
Arguments: prog_name data_file number_of_channels channel1 channel2 sampling_rate segment_size_ms shift_window_length_ms number_shifts -m m_for_filtering -i interval_file -l low_band_pass_limit -h high_band_pass_limit

Compile:g++ -Wall -g -o field_crosscorrelation  field_crosscorrelation.cpp ../../lib/libelectro.a
Author:Kevin Allen
Data: 09.10.2009
****************************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <unistd.h> // gnu c library
#include <math.h>
#include "assert.h"
#include "libelectro.h"
#include "../../config.h"
using namespace std;
int read_data_from_list_file(read_data_file& file,
			     int num_channels, int channel_no, int sampling_rate, // true for all the files
			     string* file_name, int* file_length, int* file_resofs, int num_files, //information about
			                                                                           // each file
			     short int* data, int start_index, int end_index, // to get the data
			     int last_file_index); // defined in read_data_file.cpp
                                                   // but outside the class definition
/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  bool with_i_opt=false;
  bool with_f_opt=false;
  bool with_m_opt=false;
  bool with_l_opt=false;
  bool with_h_opt=false;
  char *prog_name=argv[0];
  int num_arg_needed=8;
  int non_opt_arguments; // given by the user
  string interval_file_name; // list of intervals
  int m =8192; 
  int low_band_pass_limit;
  int high_band_pass_limit;
  // variables for the spectrum functions
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "i:fm:l:h:")) != -1)
    {
      switch (opt)
	{
	case 'i':
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
	  }
	case 'm':
	  {
	    with_m_opt=true;
	    m=atoi(optarg);
	    break;
	  }
	case 'l':
	  {
	    with_l_opt=true;
	    low_band_pass_limit=atoi(optarg);
	    break;
	  }
	case 'h':
	  {
	    with_h_opt=true;
	    high_band_pass_limit=atoi(optarg);
	    break;
	  }
	case 'f':
	  {
	    with_f_opt=true;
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
      cerr << prog_name<< " data_file number_of_channels channel1 channel2 sampling_rate segment_length_ms shift_window_length_ms number_shifts "
	   << "[-i <file_interval_list>] \n";
      cerr <<"option -i, then give the name of a file with a list of intervals\n";
      cerr <<"option -f, then arg1 is not the datafile but a file with a list of data files to process\n";
      cerr <<"option -m, then give the m value for filtering (fft), need to be a power of 2, default is " << m << "\n";
      cerr <<"option -l, then give the lower limit of the band pass filter in Hz), no filtering by default\n";
      cerr <<"option -h, then give the high limit of the band pass filter (in Hz), no filtering by default\n";
      cerr <<"you gave " << non_opt_arguments << " arg:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      cerr << "possible values for segment length with option -m: \n";
      for (int i = 10; i < 17; i++)
	{
	  cerr << (int)pow((double)2,(double)i) << '\n';
	}	
      return (1);
    }
  short* data1;
  short* data2;
  short* shifted_data2;
  int num_channels;
  int channel1;
  int channel2;
  int sampling_rate;
  int segment_length_ms;
  int segment_length;
  int shift_window_length_ms;
  int shift_window_length;
  int number_shifts;
  double shift_interval;
  int current_shift;
  short int invalid=32768; // max value for short int. the signal should never be there.
  string file_name=argv[optind];
  sscanf(argv[optind+1], "%d", &num_channels);
  sscanf(argv[optind+2], "%d", &channel1);
  sscanf(argv[optind+3], "%d", &channel2);
  sscanf(argv[optind+4], "%d", &sampling_rate);
  sscanf(argv[optind+5], "%d", &segment_length_ms);
  sscanf(argv[optind+6], "%d", &shift_window_length_ms);
  sscanf(argv[optind+7], "%d", &number_shifts);
  shift_window_length=shift_window_length_ms*sampling_rate/1000;
  shift_interval=shift_window_length/number_shifts;
  segment_length=segment_length_ms*sampling_rate/1000;
  int max_segment_length=10000000;
  string* data_file_name;
  int* data_file_length;
  int* data_file_resofs;
  int data_file_lines;
  int last_file_index1;
  int last_file_index2;
  int num_samples_all_files;
  int* start_interval;
  int* end_interval;
  int interval_lines;
  int interval_index;
  int start_segment;
  double* r_value;
  int num_segments=0;
  // set the value for band pass filter if
  // only one limit was given
  if (with_l_opt==true&&with_h_opt==false)
    {
      high_band_pass_limit=sampling_rate/2;
    }
  if (with_l_opt==false&&with_h_opt==true)
    {
      low_band_pass_limit=0;
    }
  // check the arguments
  if (num_channels <= 0)
    {
      cerr << prog_name << " num_channles should be above 0\n";
      return 1; 
    }
  if (channel1 >= num_channels || channel1 < 0)
    {
      cerr << prog_name << " channel1 should from 0 to " << num_channels-1 << "\n";
      return 1; 
    }
  if (channel2 >= num_channels || channel2 < 0)
    {
      cerr << prog_name << " channel2 should be from 0 to " << num_channels-1 << "\n";
      return 1; 
    }
  if (sampling_rate < 0)
    {
      cerr << prog_name << " sampling rate should be above 0 Hz\n";
      return 1; 
    }
  if (segment_length < shift_window_length)
    {
      cerr << prog_name << " segment_length should be larger than shift_window_length\n";
      cerr << segment_length << " " << shift_window_length << '\n';
      return 1; 
    }
  if (number_shifts <= 0)
    {
      cerr << prog_name << " number_shifts should be larger than 0\n";
      return 1; 
    }
  if (segment_length > max_segment_length)
    {
      cerr << prog_name << " segment_length should be <= max_segment_length\n";
      cerr << "segment_length: " << segment_length << " max_segment_length " << max_segment_length << '\n';
      return 1; 
    }
  if (with_l_opt==true)
    {
      if (low_band_pass_limit < 0 || low_band_pass_limit > sampling_rate/2)
	{
	  cerr << prog_name << " low_band_pass_limit should be between 0 and sampling rate/2 \n";
	  return 1; 
	}
    }
  if (with_h_opt==true)
    {
      if (high_band_pass_limit < 0 || high_band_pass_limit > sampling_rate/2)
	{
	  cerr << prog_name << " high_band_pass_limit should be between 0 and sampling rate/2 \n";
	  return 1; 
	}
    }
  if (with_l_opt==true || with_h_opt==true)
    {
      if (low_band_pass_limit>=high_band_pass_limit)
	{
	  cerr << prog_name << " low_band_pass_limit should be smaller than high_band_pass_limit\n";
	  return 1;
	}
    }
  if (!(((m | (m - 1)) + 1) / 2 == m))
    {
      cerr << prog_name << " m should be a power of 2\n";
      cerr << "try...\n";
      for (int i = 10; i < 16; i++)
	{
	  cerr << (int)pow((double)2,(double)i) << '\n';
	}	
      cerr << "for example\n";
      return 1; 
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
      data_file_name = new string[data_file_lines];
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
  // create object to read from data files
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
	  delete[] start_interval;
	  delete[] end_interval;
	  return 1;
	}
    }
  else // if the option interval was not given, make an interval covering all data files
    {
      interval_lines=1;
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      start_interval[0]= 0;
      end_interval[0] = num_samples_all_files-1;
    }
  
  // check that start interval is smaller than end interval
  if(check_interval_chronology_within(prog_name, 
				      interval_lines, 
				      start_interval, 
				      end_interval)==false)
    {
      cerr << prog_name << " make sure your intervals are chronological\n";
      return 1; 
    }
  make_sure_interval_ends_before_end_file(prog_name,
					  interval_lines,
					  start_interval,
					  end_interval,
					  num_samples_all_files);
  

  
  
  data1 = new short int[segment_length]; 
  data2 = new short int[segment_length];
  shifted_data2 = new short int [segment_length];
  r_value= new double [number_shifts];
  set_array_to_value (r_value, number_shifts,0);
  last_file_index1=0;
  last_file_index2=0;
  num_segments=0;
  data_file.set_file_parameters(data_file_name[last_file_index1],num_channels,sampling_rate);
  interval_index=0;
  start_segment=start_interval[interval_index];

  // loop until all the intervals are done for each interval and process segments
  // only use continuous segment, throw away the incomplete segments
  while (interval_index < interval_lines) 
    {
      /*
      cerr << "interval: " <<  interval_index << " "  
	   << start_interval[interval_index] << " "
	   << end_interval[interval_index] << " "
	   << start_segment << " " 
	   << start_segment+segment_length << '\n'; */

      
      // if the segment is entirely within the interval
      if (start_segment>=start_interval[interval_index]&&
	  start_segment+segment_length<=end_interval[interval_index])
	{
	  // read a segment of data for first channel
	  read_data_from_list_file(data_file,num_channels,channel1,sampling_rate,data_file_name,
				   data_file_length,data_file_resofs,data_file_lines,
				   data1,start_segment,start_segment+segment_length,
				   last_file_index1);
	  // read the same segment of data for the 2 channel
	  read_data_from_list_file(data_file,num_channels,channel2,sampling_rate,data_file_name,
				   data_file_length,data_file_resofs,data_file_lines,
				   data2,start_segment,start_segment+segment_length,
				   last_file_index2);
	  
	  // filter the signal here
	  if (with_l_opt || with_h_opt)
	    {
	      band_pass_filter_one_channel_fftw(prog_name, data1, segment_length, m, sampling_rate, low_band_pass_limit, high_band_pass_limit);
	      band_pass_filter_one_channel_fftw(prog_name, data2, segment_length, m, sampling_rate, low_band_pass_limit, high_band_pass_limit);
	    }
	  
	  /// loop for all the shifts of segment2 to do
	  for (int i = 0; i < number_shifts; i++)
	    {
	      // shift data form 2nd channel
	      current_shift=0-(shift_window_length/2)+(int)(i*shift_interval);
	      if (current_shift<0)
		{
		  // shift backward 
		  for (int j = 0; j < segment_length+current_shift; j++)
		    {
		      shifted_data2[j]=data2[j-current_shift]; 
		    }
		  // pad the end of segment with invalid
		  for (int j = segment_length+current_shift; j < segment_length; j++)
		    {
		      shifted_data2[j]=invalid;
		    }
		}
	      if (current_shift>=0)
		{
		  // pad the beginning of segment with invalid
		  for(int j = 0; j < current_shift; j++)
		    {
		      shifted_data2[j]=invalid;
		    }
		  // shift forward
		  for (int j = current_shift; j < segment_length-current_shift;j++)
		    {
		      shifted_data2[j]=data2[j-current_shift];
		    }
		}
	      r_value[i]=r_value[i]+correlation(prog_name, data1, shifted_data2, segment_length, invalid);	     
	    }
	  start_segment=start_segment+segment_length;
	  num_segments++;
	}
      if (start_segment+segment_length>end_interval[interval_index])
	{ //move to next interval
	  interval_index++;
	  start_segment=start_interval[interval_index];
	}
    }
  
  // work is done, time to print the output
  if (num_segments==0)
    {
      cerr << prog_name << ": no valid segment in the data to do crosscorrelation\n";
      cerr << "there will be no output\n";
    }
  else
    {
      for (int i = 0; i < number_shifts; i++)
	{
	  current_shift=0-(shift_window_length/2)+(int)(i*shift_interval);
	  r_value[i]=r_value[i]/num_segments;
	  cout << (double)current_shift/(sampling_rate/1000) << " " << r_value[i] << '\n';
	}
    }
  delete[] data1;
  delete[] data2;
  delete[] shifted_data2;
  delete[] data_file_name;
  delete[] data_file_length;
  delete[] data_file_resofs;
  delete[] start_interval;
  delete[] end_interval;
  delete[] r_value;
}
