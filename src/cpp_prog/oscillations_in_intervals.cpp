/****************************************************************************
Copyright (C) 2010 Kevin Allen
Program to print the time point of each oscillation in intervals 

Steps : 1) bandpass filter the data in needed frequency
        2) read the interval file
        3) print the time point of each cycle
             either 1)  the +to- crossings for beginning and end of interval
                    2) +to-0-crossing trough -to+0crossing peak +to-0crossing
Option -z : print the + to - zero crossing as beginning and end of oscillation
       -a : print a five-time-point cycle, +to- trough -to+ peak +to-
       -p : print the filtered channel, for debugging

Author: Kevin Allen
Date: 12-10-2009
Compile: g++ -Wall -g -o oscillations_in_intervals oscillations_in_intervals.cpp../../lib/libelectro.a 

****************************************************************************/
#include <string>
#include <iostream>
#include <fstream>
#include <unistd.h> // gnu c library
#include <math.h>
#include "libelectro.h"
#include "../../config.h"
using namespace std;
/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  char *prog_name=argv[0];
  // parce the arguments from the command line
  int num_arg_needed=7;
  int non_opt_arguments; // given by the user
  bool with_z_opt=false;
  bool with_a_opt=false;
  bool with_p_opt=false;
  int opt; // to get the option
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "azp")) != -1)
    {
      switch (opt)
	{
	case  'a':
	  {
	    with_a_opt=true;
	    break;
	  }
	case  'z':
	  {
	    with_z_opt=true;
	    break;
	  }
	case 'p':
	  {
	    with_p_opt=true;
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
      cerr 	<< argv[0] << " takes 8 args" 
		<<" (prog_name file_name num_channels channel_of_interest sampling_rate lower_limit_filter higher_limit_filter interval_file)" << '\n';
      cerr << "Here is an example: prog_name jc24-1404-0405.dat 64 2 20000 30 80 interval_file" << '\n';

      cerr << "Channels of interest is from 0 to number_channels-1\n"
	   << "Sampling_rate is in Hz\n"
	   << "Limits for band pass filtering are in Hz\n"
	   << "Interval file should have two values per line\n";
      cerr << "option p, print the filtered data (for debugging)\n"
	   << "option z, print the pos to neg zero crossings of each oscillation\n"
	   << "option a, print the 5 point oscillation (0 crossings, plus trough and peak\n"
	   << "phase 0 is the positive to negative crossing\n";

      cerr << "what was given\n" ;
      for (int i = 0; i < argc; i++)
	{
	  cerr << "argv " << i << ":" <<  argv[i] << '\n';
	}

      return (1);
    }


 // window size for the block of data to fft, needs to be a pow of 2
 short* file_data;
 int num_channels; // number of channels in file
 int channel_to_scan; // channels of interest
 int sampling_rate; 
 int total_samples;
 int lower_limit_filter;
 int higher_limit_filter;
 char *file_name = argv[optind];
 sscanf(argv[optind+1],"%d",&num_channels);
 sscanf(argv[optind+2],"%d",&channel_to_scan);
 sscanf(argv[optind+3],"%d",&sampling_rate);
 sscanf(argv[optind+4],"%d",&lower_limit_filter);
 sscanf(argv[optind+5],"%d",&higher_limit_filter);
 string interval_file_name=argv[optind+6];

 /// for the intervals
 int* start_interval;
 int* end_interval;
 int interval_lines = 0;

 // for the fast fourier transform (filtering)
 int m = 65536; // if smaller can create artefacts in filtered data
 
 // for the zerocrossing detection
 int is_positive;
 int start_osc;
 int end_osc;

 // for the 5 point cycle detection
 int p_to_n_crossing;
 int trough;
 int n_to_p_crossing;
 int peak;
 int oscillation_part;
 int prev_diff;
 int next_diff;
 // min distance between points in cycle, this is to remove any artfacts due to end of window

 // to check if the detected oscillation is approximately in the right frequencies
 int min_diff_between_point=(sampling_rate/higher_limit_filter)/8;// too fast
 int max_diff_between_point=(sampling_rate/lower_limit_filter)/2; // too slow
 int num_invalid_cycles;
 int num_cycles;
 // max of sample to read in memory
 int max_size_to_read=250000000; //500 Mb given it is in small int
 
 ///////////////////////////////////////////////////////////////
 // do some check for arguments

 if (with_z_opt==false&&with_a_opt==false&&with_p_opt==false)
   {
     cerr << prog_name << " to get an output you need option -a or -z\n";
     return 1;
   }
 if (with_z_opt==true&&with_a_opt==true)
   {
     cerr << prog_name << " choose -a or -z, not both\n";
     return 1;
   }
 if (channel_to_scan < 0 || channel_to_scan > num_channels -1)
   {
     cerr << prog_name << " channel_to_scan should be between 0 and " << num_channels-1 << "\n";
     return 1;
   }
 if (sampling_rate < 0)
   {
     cerr << prog_name <<  " sampling rate should be larger than 0\n";
     return 1;
   }
 if (lower_limit_filter < 0 || lower_limit_filter > sampling_rate/2)
   {
     cerr << prog_name << " lower_limit_filter should be between 0 and " << sampling_rate/2 << "\n";
     return 1;
   }

 if (higher_limit_filter < lower_limit_filter || higher_limit_filter > sampling_rate/2)
   {
     cerr << prog_name << " higher_limit_filter should be between " << lower_limit_filter << " and " << sampling_rate/2 << "\n";
     return 1;
   }
 
 
 /////////////////////////////////////////////////////////////////////////
 // read the interval file 
 /////////////////////////////////////////////////////////////////////////
 if(! file_length(prog_name,interval_file_name, interval_lines))
   {
     return 1;
   }
 start_interval = new  int[interval_lines];
 end_interval = new int [interval_lines];
 if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
   {
     delete[] start_interval;
     delete[] end_interval;
     return 1;
   }
 if (!check_interval_chronology(prog_name,interval_lines,start_interval,end_interval))
   {
     cerr << prog_name << " need to have the interval chronologically organized \n";
     return 1;
   }  

 
 ////////////////////////////////////////////////////////////////
 struct data_file_si df; // create the structure for file
 if(init_data_file_si(&df,file_name,num_channels)!=0) // initialize
   {
     cerr << prog_name << ": problem initialisation of file " << file_name << '\n';
     return 1;
   }
  // get the number of samples for the entire file
  total_samples=df.num_samples_in_file;
  
 if (total_samples > max_size_to_read)
   {
     cerr << prog_name << " total_samples in " << file_name << " is larger than " << max_size_to_read << '\n';
     return 1;
   }
 // check if there are intervals that start or ends after the end of the file
 for (int i = 0 ; i < interval_lines; i++)
   {
     if (start_interval[i]>=total_samples)
       {
	 cerr << prog_name << " start interval after the end of data file \n" 
	      << start_interval[i] << " " << total_samples << '\n'
	      << "this interval will not be used\n";
	 start_interval[i]=total_samples-1;
	 end_interval[i]=total_samples-1;
       }
     if (end_interval[i]>=total_samples)
       {
	 cerr << prog_name << " end interval after the end of data file \n" 
	      << end_interval[i] << " " << total_samples << '\n'
	      << "set to the end of the file\n";
	 end_interval[i]=total_samples-1;
       }
   }

 // arrays read the file
 file_data = new short [total_samples];

 // read data
 if(data_file_si_get_data_one_channel(&df,channel_to_scan,file_data,0,total_samples)!=0)
   {
     cerr << prog_name << ": problem getting data from " << file_name << "\n";
     return 1;
   }
 // band pass filter
 band_pass_filter_one_channel_fftw(prog_name,file_data, total_samples,m,sampling_rate,lower_limit_filter,higher_limit_filter);
  
 // this option was used to look at the filetered data for artefacts
 // in signal
 if (with_p_opt==true)
   {
     for (int i = 0; i < total_samples ; i++)
       {
	 cout << file_data[i] << '\n';
       }
   }
 // detect the beginning and end of oscillation, pos to neg zero crossings
 // that is the old way of doing it
 if (with_z_opt==true)
   {
     for(int i = 0; i < interval_lines; i++)
       {
	 is_positive=0;
	 start_osc=-1;
	 for(int j = start_interval[i]; j < end_interval[i]; j++)
	   {
	     // if was positive and now negative
	     if((is_positive==1) && (file_data[j]<=0))
	       {
		 if (start_osc!=-1)
		   {
		     end_osc=j;
		     cout << start_osc << " " << end_osc << '\n';
		   }
		 // set the beginning for next oscillation
		 start_osc=j;
	       }
	     if(file_data[j]>0)
	       {
		 is_positive=1;
	       }
	     if(file_data[j]<=0)
	       {
		 is_positive=0;
	       }
	   }
       }
   }
 
 if (with_a_opt==true)
   {
     num_invalid_cycles=0;
     num_cycles=0;
     for(int i = 0; i < interval_lines; i++)
       {
	 // beginning of one interval
	 oscillation_part=0;
	 // loop through all the data point in the interval
	 for(int j = start_interval[i]+1; j < end_interval[i]-1; j++) // start and stop at +1 and -1 to 
	                                                              // save all the if statments needed
	                                                              // unlikely to affect anything
	   {
	     if (oscillation_part==0)
	       {// look for the first p to n crossing (beginning of cycle)
		 if (file_data[j]<0&&file_data[j-1]>=0)
		   {
		     p_to_n_crossing=j; 
		     oscillation_part=1; // look for next point
		   }
	       }
	     if (oscillation_part==1)
	       { 
		 // look for the trough
		 prev_diff =j-1;
		 next_diff =j+1;
		 // if previous data = current data, look before
		 while (file_data[prev_diff]==file_data[j]&&prev_diff-1>0) // -1 to check agains artefact
		   {
		     prev_diff--;
		   }
		 while (file_data[next_diff]==file_data[j]&&next_diff+1<end_interval[i]) // +1 to check agains artefact
		   {
		     next_diff++;
		   }
		 if (file_data[prev_diff-1] >= file_data[prev_diff] &&
		     file_data[prev_diff]   >  file_data[j] &&
		     file_data[j]           <  file_data[next_diff] &&
		     file_data[next_diff+1] >= file_data[next_diff] )
		   {
		     trough = (next_diff+prev_diff)/2; // the mean
		     oscillation_part=2;
		     // can move j to next diff
		     j=next_diff;
		   }
	       }
	     if (oscillation_part==2)
	       { // look for the n to p crossing
		 if (file_data[j]>0&&file_data[j-1]<=0)
		   {
		     n_to_p_crossing=j; 
		     oscillation_part=3; // look for next point
		   }
	       }
	     if (oscillation_part==3)
	       { // look for the peak
		 prev_diff =j-1;
		 next_diff =j+1;
		 // if previous data = current data, look before
		 while (file_data[prev_diff]==file_data[j]&&prev_diff-1>0)// -1 to be able to check agains artefact
		   {
		     prev_diff--;
		   }
		 while (file_data[next_diff]==file_data[j]&&next_diff+1<end_interval[i])// +1 to be able to check agains artefact
		   {
		     next_diff++;
		   }
		 if (file_data[prev_diff-1] <= file_data[prev_diff] &&
		     file_data[prev_diff]   <  file_data[j] && 
		     file_data[next_diff]   <  file_data[j] &&
		     file_data[next_diff+1] <= file_data[next_diff])
		   {
		     peak=(next_diff+prev_diff)/2;// the mean
		     oscillation_part=4;
		     // can move j to next diff
		     j=next_diff;
		   }
	       }
	     if (oscillation_part==4)
	       { // look for the p to n crossing (end of cycle)
		 if (file_data[j]<0&&file_data[j-1]>=0)
		   {
		     num_cycles++;
		     if (trough-p_to_n_crossing>min_diff_between_point &&
			 n_to_p_crossing-trough>min_diff_between_point &&
			 peak-n_to_p_crossing>min_diff_between_point &&
			 j-peak>min_diff_between_point &&
			 trough-p_to_n_crossing<max_diff_between_point &&
			 n_to_p_crossing-trough<max_diff_between_point &&
			 peak-n_to_p_crossing<max_diff_between_point &&
			 j-peak<max_diff_between_point)
		       {
			 // we have the 5 points for the cycle
			 // check if the interval between points is at least 1/15 of cyle
			 // you can print the cycle
			 cout << p_to_n_crossing << " " 
			      << trough << " "
			      << n_to_p_crossing << " "
			      << peak << " " 
			      << j << '\n';
		       }
		     else
		       {
			 num_invalid_cycles++;
		       }
		     trough = -1;
		     n_to_p_crossing =-1;
		     peak = -1;
		     // we also have the beginning of the next oscillation
		     p_to_n_crossing=j;
		     oscillation_part=1;
   		   }
	       }
	   }
       }
   }
 delete [] file_data; 
 delete [] start_interval;
 delete [] end_interval;
 return 0; 
}
