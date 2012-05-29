/*****************************************************************************
Copyright (C) 2010 Kevin Allen
print_channel.cpp
Purpose: output raw data from a channel for selected periods of time
         can work on many data files at the same time, using the opt -f

Arguments: prog_name data_file number_of_channels channel_of_interest sampling_rate

Compile:g++ -Wall -g -o print_channel print_channel.cpp ../../lib/libelectro.a

Author:Kevin Allen
Data: 27.06.2009
****************************************************************************/
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <unistd.h> // gnu c library
#include <math.h>
#include "libelectro.h"
#include "../../config.h"

int read_data_from_list_file(read_data_file& file,
			     int num_channels, int channel_no, int sampling_rate, // true for all the files
			     string* file_name, int* file_length, int* file_resofs, int num_files, //information about
			                                                                           // each file
			     short int* data, int start_index, int end_index, // to get the data
			     int last_file_index); // to save time if we read from the same file as the last call.




using namespace std;
/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  bool with_i_opt=false;
  bool with_m_opt=false;
  bool with_f_opt=false;
  bool with_h_opt=false;
  bool with_l_opt=false;
  bool with_w_opt=false;
  bool with_y_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=4;
  int non_opt_arguments; // given by the user
  string interval_file_name; // list of intervals
  // variables for the spectrum functions
  int m =16384;
  double low_frequency=0;
  double high_frequency=10000;
  double low_frequency_2=0;
  double high_frequency_2=10000;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "i:m:fl:h:y:w:")) != -1)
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
	case 'f':
	  {
	    with_f_opt=true;
	    break;
	  }
	case 'l':
	  {
	    with_l_opt=true;
	    low_frequency=atoi(optarg);
	    break;
	  }
	case 'h':
	  {
	    with_h_opt=true;
	    high_frequency=atoi(optarg);
	    break;
	  }
	case 'w':
	  {
	    with_w_opt=true;
	    low_frequency_2=atoi(optarg);
	    break;
	  }
	case 'y':
	  {
	    with_y_opt=true;
	    high_frequency_2=atoi(optarg);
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
      cerr << prog_name<< " dat_file num_channels channel_of_interest sampling_rate "
	   << "[-i <file_interval_list>] [-m <value>]";
      cerr <<"option -i, then give the name of a file with a list of intervals\n";
      cerr <<"option -f, then arg1 is not the datafile but a file with a list of data files to process\n";
      cerr <<"option -m, set value of m, should be pow 2, data segments will have size of 2M, output will have M+1 number of frequencies (see page 652 Numerical Recipies 3rd)\n";
      cerr <<"options -l and -h, to give a frequency range for output\n";
      cerr <<"options -w and -y, to give a second frequency range (will do two band filters)\n";
      cerr << "output: interval_no data\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  short* data;
  int num_channels;
  int channel_to_scan;
  int sampling_rate;
  string file_name=argv[optind];
  string* data_file_name;
  int* data_file_length;
  int* data_file_resofs;
  int data_file_lines;
  int last_file_index;
  int num_samples_all_files;
  sscanf(argv[optind+1], "%d", &num_channels);
  sscanf(argv[optind+2], "%d", &channel_to_scan);
  sscanf(argv[optind+3], "%d", &sampling_rate);
  int* start_interval;
  int* end_interval;
  int interval_lines;
  int interval_index;
  int longest_interval_length;
  if (with_h_opt==false)
    {
      high_frequency=sampling_rate/2; // Nyquist critical frequency (two sample points per cycle)
    }
  if (with_y_opt==false)
    {
      high_frequency_2=sampling_rate/2; // Nyquist critical frequency (two sample points per cycle)
    }


  // check the arguments
  if (num_channels <= 0)
    {
      cerr << prog_name << " num_channles should be above 0\n";
      return 1; 
    }
  if (channel_to_scan >= num_channels)
    {
      cerr << prog_name << " channel_to_scan should be smaller than " << num_channels << "\n";
      return 1; 
    }
  if (sampling_rate < 0)
    {
      cerr << prog_name << " sampling rate should be above 0 Hz\n";
      return 1; 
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
  if (high_frequency>sampling_rate/2)
    {
      cerr << prog_name << " high_frequency can't be above the Nyquist frequency (sampling_rate/2)\n";
      return 1; 
    }
  if (high_frequency_2>sampling_rate/2)
    {
      cerr << prog_name << " high_frequency_2 can't be above the Nyquist frequency (sampling_rate/2)\n";
      return 1; 
    }
  if (low_frequency<0)
    {
      cerr << prog_name << " low_frequency should not be below 0\n";
      return 1; 
    }
  if (low_frequency_2<0)
    {
      cerr << prog_name << " low_frequency_2 should not be below 0\n";
      return 1; 
    }
  if (low_frequency>=high_frequency)
    {
      cerr << prog_name << " low_frequency should be smaller than high_frequency\n";
      cerr << "low : " << low_frequency << " high: "  << high_frequency << '\n';
      return 1; 
    }
  if (low_frequency_2>=high_frequency_2)
    {
      cerr << prog_name << " low_frequency_2 should be smaller than high_frequency_2\n";
      cerr << "low : " << low_frequency_2 << " high: "  << high_frequency_2 << '\n';
      return 1; 
    }
  if (with_y_opt!=with_w_opt)
    {
      cerr << prog_name << " you need to use opt y and w together\n";
      return 1;
    }
  if (with_y_opt==true&&(with_l_opt==false||with_h_opt==false))
    {
      cerr << prog_name << " to use y option, you also need to use l and h\n";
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
  // create object to read from data files, define in read_data_file.h, which is included in file_function.h
  read_data_file data_file(data_file_name[0],num_channels,sampling_rate);
  for (int i = 0; i < data_file_lines; i++)
    {
      data_file.set_file_parameters(data_file_name[i],num_channels,sampling_rate);
      data_file_length[i]=data_file.get_num_samples_in_file();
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
	  return 1;
	}
      // get the data in the array res_data
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
	{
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
  
  longest_interval_length=get_longest_interval_length(prog_name, 
						      interval_lines, 
						      start_interval, 
						      end_interval);
  data = new short[longest_interval_length];
  ///////////////////////////////////////
  /// read the data from each interval///
  ///////////////////////////////////////
  last_file_index=0;
  data_file.set_file_parameters(data_file_name[last_file_index],num_channels,sampling_rate);
  interval_index=0;
  for (int i = 0; i < interval_lines; i++) 
    {
      read_data_from_list_file(data_file,num_channels,channel_to_scan,sampling_rate,data_file_name,
			       data_file_length,data_file_resofs,data_file_lines,
			       data,start_interval[i],end_interval[i],
			       last_file_index);

      if ((with_l_opt==true || with_h_opt==true)&&with_y_opt==false)
	{
	  // band pass filter the data
	  band_pass_filter_one_channel_fftw(argv[0], data, end_interval[i]-start_interval[i],m ,sampling_rate, low_frequency, high_frequency);
	}
      if (with_l_opt==true && with_y_opt==true)
	{	  
	  // do dual-band pass filter of the data
	  dual_band_pass_filter_one_channel_fftw(argv[0], data, end_interval[i]-start_interval[i],m ,sampling_rate, low_frequency, high_frequency, low_frequency_2,high_frequency_2);
	}
	// print the data
      for (int j = 0; j < end_interval[i]-start_interval[i]; j++)
	{
	  cout << i << " " << data[j] << '\n';
	}
    }
  delete[] data;
  delete[] data_file_name;
  delete[] data_file_length;
  delete[] data_file_resofs;
  delete[] start_interval;
  delete[] end_interval;
}
