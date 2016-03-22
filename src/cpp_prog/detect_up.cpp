/****************************************************************************
Copyright (C) 2010 Kevin Allen
detect_up
Purpose: detect the up segment of a square pulse on a recording channel of a dat file
Arguments : dat_file num_channels channel size_of_up refractory_period
Author:Kevin Allen
Date 09.08.2010

****************************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <math.h>
#include <unistd.h> // gnu c library
#include "libelectro.h"
#include "../../config.h"
using namespace std;

void detect_up_square_wave(short* dat,int dat_size, int window_size, int treshold);
void detect_down_square_wave(short* dat,int dat_size, int window_size, int treshold);
void detect_up_and_down_square_wave(short* dat,int dat_size, int window_size, int treshold);
void detect_down_and_up_square_wave(short* dat,int dat_size, int window_size, int treshold);

/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  int num_arg_needed=5; // required
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];
  bool with_i_opt=false; // flag
  bool with_d_opt=false; // flag
  bool with_f_opt=false;
  bool with_D_opt=false;
  int opt; // to get the option
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "idfD")) != -1)
    {
      switch (opt)
	{
	case  'i':
	  {
	    with_i_opt=true;
	    break;
	  }
	case  'd':
	  {
	    with_d_opt=true;
	    break;
	  }
	case 'f':
	  {
	    with_f_opt=true;
	    break;
	  }
	case 'D':
	  {
	    with_D_opt=true;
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
      cerr 	<< "Usage for " << prog_name << " is \n"
		<< prog_name << " dat_file num_channels channel voltage_diff window_size\n";
      cerr <<"Here is an example: " << prog_name << " jc24-1404_04.dat 64 63 10000 10" << '\n';
      cerr <<"opt -i: print the up and down of the square pulses\n";
      cerr <<"opt -d: print the downs\n";
      cerr <<"opt -D: print the down and up of the square pulses\n";
      cerr <<"opt -f: use the first argument as a file containing the names of a list of .dat files\n";
      cerr <<"in Heidelberg, a voltage_diff of 15000 and window of 10 is ok with the tracking system\n";
      cerr << "you gave " << argc <<" " << non_opt_arguments << " arguments\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << "argv["<<i<<"] : " << argv[i] << "\n";
	}
      return (1);
    }
  
  char* file_name = argv[optind];
  string* data_file_name;
  int data_file_lines;
  struct group_data_file_si gdf;

  string line;
  int num_channels;
  int synch_channel;
  int num_samples;
  int treshold;
  int window_size;
  short* data;
 sscanf(argv[optind+1], "%d" , &num_channels);
 sscanf(argv[optind+2], "%d" , &synch_channel);
 sscanf(argv[optind+3], "%d" , &treshold);
 sscanf(argv[optind+4], "%d" , &window_size);
 
 if (num_channels<=0)
   {
     cerr << prog_name << ": number of channels should be larger than 0\n";
     return 1;
   }
 if (synch_channel < 0 || synch_channel > num_channels -1)
   {
     cerr << prog_name << ": synch_channel sould be between 0 and " << num_channels-1 << "\n";
     return 1;
   }
 if(window_size<=0)
   {
     cerr << prog_name << ": window size should be larger than 0 and an even number\n";
     return 1;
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

 num_samples=gdf.num_samples_all_files;
 
 // allocate memory for the tracking channel
 data = new short [ num_samples ];
 
 if ((group_data_file_si_get_data_one_channel(&gdf,synch_channel,data,0,num_samples))!=0)
   {
     fprintf(stderr,"%s, error reading from data file\n",argv[0]);
     return 1;
   }


 if (with_i_opt)
   detect_up_and_down_square_wave(data, num_samples, window_size, treshold);
 if(with_d_opt)
   detect_down_square_wave(data, num_samples, window_size, treshold);
 if(with_D_opt)
  detect_down_and_up_square_wave(data, num_samples, window_size, treshold);
 if(with_i_opt==false&&with_d_opt==false&&with_D_opt==false)
   {
     detect_up_square_wave(data, num_samples, window_size, treshold);
   }
 

 // need to free memeory for the group_data_file???
 delete[] data;
 delete[] data_file_name;
 return 0;
}



void detect_up_square_wave(short* dat,int dat_size, int window_size, int treshold)
{
  int half_window;
  double mean_1=0;
  double mean_2=0;
  double sum_1=0;
  double sum_2=0;
  int index_max_change;
  double max_change;
  double change;

  // window size needs to be even
  if (window_size%2 != 0)
    {
      window_size++;
    }
  
  half_window=window_size/2;
  for (int i = 0 ; i < dat_size-window_size; i++)
    {
      
      sum_1=0;
      sum_2=0;
      for (int j = i ; j < i+half_window; j++)
	{
	  sum_1=sum_1+dat[j];
	}
      for (int j = i+half_window; j < i+window_size; j++)
	{
	  sum_2 = sum_2+dat[j];
	}
      mean_1=sum_1/half_window;
      mean_2=sum_2/half_window;
      // check for treshold
      if (mean_2-mean_1 > treshold)
	{
	  // get the exact time of the largest positive deflection in window
	  max_change=0;
	  index_max_change=i;
	  for (int k=1; k<window_size;k++)
	    {
	      change=dat[i+k]-dat[i+k-1];
	      if(change>max_change)
		{
		  max_change=change;
		  index_max_change=k+i;
		}
	    }
	  // print time stamps where the largest positive change was detected
	  cout << index_max_change<< '\n'; 
	  // move forward in the data to avoid detecting twice the same event
	  i=index_max_change; // the for loop will increment i by 1 in addition
	}
    }
}

void detect_down_square_wave(short* dat,int dat_size, int window_size, int treshold)
{
  int half_window;
  double mean_1=0;
  double mean_2=0;
  double sum_1=0;
  double sum_2=0;
  int index_max_change;
  double max_change;
  double change;

  // window size needs to be even
  if (window_size%2 != 0)
    {
      window_size++;
    }
  
  half_window=window_size/2;
  for (int i = 0 ; i < dat_size-window_size; i++)
    {
      sum_1=0;
      sum_2=0;
      for (int j = i ; j < i+half_window; j++)
	{
	  sum_1=sum_1+dat[j];
	}
      for (int j = i+half_window; j < i+window_size; j++)
	{
	  sum_2 = sum_2+dat[j];
	}
      mean_1=sum_1/half_window;
      mean_2=sum_2/half_window;
      // check for treshold
      if (mean_1-mean_2 > treshold)
	{
	  // get the exact time of the largest negative deflection in window
	  max_change=0;
	  index_max_change=i;
	  for (int k=1; k<window_size;k++)
	    {
	      change=dat[i+k-1]-dat[i+k];
	      if(change>max_change)
		{
		  max_change=change;
		  index_max_change=k+i;
		}
	    }
	  // print time stamps where the largest negative change was detected
	  cout << index_max_change<< '\n'; 
	  // move forward in the data to avoid detecting twice the same event
	  i=index_max_change; // the for loop will increment i by 1 in addition
	}
    }
}


void detect_up_and_down_square_wave(short* dat,int dat_size, int window_size, int treshold)
{
  int half_window;
  double mean_1=0;
  double mean_2=0;
  double sum_1=0;
  double sum_2=0;
  int index_max_positive_change;
  int index_max_negative_change;
  double max_change;
  double change;
  

  // window size needs to be even
  if (window_size%2 != 0)
    {
      window_size++;
    }
  
  half_window=window_size/2;
  for (int i = 0 ; i < dat_size-window_size; i++)
    {
      sum_1=0;
      sum_2=0;
      for (int j = i ; j < i+half_window; j++)
	{
	  sum_1=sum_1+dat[j];
	}
      for (int j = i+half_window; j < i+window_size; j++)
	{
	  sum_2 = sum_2+dat[j];
	}
      mean_1=sum_1/half_window;
      mean_2=sum_2/half_window;
      // check for treshold
      if (mean_2-mean_1 > treshold)
	{
	  // get exact time of positive deflection in window
	  max_change=0;
	  index_max_positive_change=0;
	  for (int k=1; k<window_size;k++)
	    {
	      change=dat[i+k]-dat[i+k-1];
	      if(change>max_change)
		{
		  max_change=change;
		  index_max_positive_change=i+k;
		}
	    }
	  // now we need to move forward and detect the down event as we would for the up
	  for (int k=index_max_positive_change ; k<dat_size-window_size;k++)
	    {
	      sum_1=0;
	      sum_2=0;
	      for (int j = k ; j < k+half_window; j++)
		{
		  sum_1=sum_1+dat[j];
		}
	      for (int j = k+half_window; j < k+window_size; j++)
		{
		  sum_2 = sum_2+dat[j];
		}
	      mean_1=sum_1/half_window;
	      mean_2=sum_2/half_window;
	      // check for treshold
	      if (mean_1-mean_2 > treshold)
		{
		  
		  max_change=0;
		  index_max_negative_change=0;
		  for (int m=1; m<window_size;m++)
		    {
		      change=dat[k+m-1]-dat[k+m];
		      if(change>max_change)
			{
			  max_change=change;
			  index_max_negative_change=k+m;
			}
		    }
		  k=dat_size; // to stop looking for downs, get out of "for (int k " loop
		  // move i to start looking for next up just after the detected down
		  i=index_max_negative_change; // the for loop will increment i by 1
		  cout << index_max_positive_change << " " << index_max_negative_change << '\n';		  
		}
	    }
	}
    }
}
void detect_down_and_up_square_wave(short* dat,int dat_size, int window_size, int treshold)
{
  int half_window;
  double mean_1=0;
  double mean_2=0;
  double sum_1=0;
  double sum_2=0;
  int index_max_positive_change;
  int index_max_negative_change;
  double max_change;
  double change;
  

  // window size needs to be even
  if (window_size%2 != 0)
    {
      window_size++;
    }
  
  half_window=window_size/2;
  for (int i = 0 ; i < dat_size-window_size; i++)
    {
      sum_1=0;
      sum_2=0;
      for (int j = i ; j < i+half_window; j++)
	{
	  sum_1=sum_1+dat[j];
	}
      for (int j = i+half_window; j < i+window_size; j++)
	{
	  sum_2 = sum_2+dat[j];
	}
      mean_1=sum_1/half_window;
      mean_2=sum_2/half_window;
      // check for treshold
      if (mean_1 - mean_2 > treshold)
	{
	  // get exact time of negative deflection in window
	  max_change=0;
	  index_max_negative_change=0;
	  for (int k=1; k<window_size;k++)
	    {
	      change=dat[i+k-1]-dat[i+k];
	      if(change>max_change)
		{
		  max_change=change;
		  index_max_negative_change=i+k;
		}
	    }
	  // now we need to move forward and detect the down event as we would for the up
	  for (int k=index_max_negative_change ; k<dat_size-window_size;k++)
	    {
	      sum_1=0;
	      sum_2=0;
	      for (int j = k ; j < k+half_window; j++)
		{
		  sum_1=sum_1+dat[j];
		}
	      for (int j = k+half_window; j < k+window_size; j++)
		{
		  sum_2 = sum_2+dat[j];
		}
	      mean_1=sum_1/half_window;
	      mean_2=sum_2/half_window;
	      // check for treshold
	      if (mean_2-mean_1 > treshold)
		{
		  
		  max_change=0;
		  index_max_positive_change=0;
		  for (int m=1; m<window_size;m++)
		    {
		      change=dat[k+m]-dat[k+m-1];
		      if(change>max_change)
			{
			  max_change=change;
			  index_max_positive_change=k+m;
			}
		    }
		  k=dat_size; // to stop looking for downs, get out of "for (int k " loop
		  // move i to start looking for next up just after the detected down
		  i=index_max_negative_change; // the for loop will increment i by 1
		  cout << index_max_negative_change << " " << index_max_positive_change << '\n';		  
		}
	    }
	}
    }
}
