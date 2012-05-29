/**************************************************************
Copyright (C) 2010 Kevin Allen
epochs.cpp
Purpose: print the intervals for the oscillation epochs
         an epoch has an interval with above threshold and 
         extend back and forth until power drops below limits
Arguments: file_with_power threshold limit
Option: -s, then the threshold and limit is in standard deviation, otherwise use value 
        -p, then the output is start_epochs peak_power_epochs end_epochs peak_power
Compile:g++ -Wall -g -o epochs epochs.cpp read_data_file.cpp ../../lib/libelectro.a
std::cout start_time end_time
Author:Kevin Allen
Date:25.06.2009
***************************************************************/
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <math.h>
#include <unistd.h> // gnu c library
#include "libelectro.h"
#include "../../config.h"

using namespace std;
/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  // parce the arguments from the command line
  int num_arg_needed=3; // required
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];
  bool with_s_opt=false;
  bool with_p_opt=false;
  int opt; // to get the option
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "sp")) != -1)
    {
      switch (opt)
	{
	case 's':
	  {
	    with_s_opt=true;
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
      cerr << "Usage for " << prog_name << " is \n";
      cerr << prog_name
	   << " file_with_power threshold_sd limit_sd\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404_01.swr_power 400 300" << '\n';
      cerr << '\n';
      cerr <<"will output the epochs that have a value above threshold and extend until it drops below the limit\n";
      cerr <<"option s: threshold and value are in standard deviation instead of value\n";
      cerr <<"option p: output the start_time peak_time end_time peak_power\n";
      cerr << "output: start end\n\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  // get the required, non-option arguments
  string file_name = argv[optind];
  float threshold_sd; // from arg (meaning depends on option)
  float limit_sd; // from arg
  double mean_power;
  double sd_power;
  double threshold;
  double limit;
  sscanf(argv[optind+1], "%f", &threshold_sd);
  sscanf(argv[optind+2], "%f", &limit_sd);
  // to get data form the files
  int* start;
  int* end;
  double* power; // store the clu no for pairs
  int file_lines = 0;
  int back;
  int forward;
  double peak_power;
  int peak_index;
  int peak_time;
  int epoch_length;
  double* one_epoch;
  
  if (threshold_sd <= limit_sd)
    {
      cerr << prog_name << ": threshold should be higher than limit\n"
	   << threshold_sd << " < " << limit_sd << '\n';
      return 1;
    }
  
  /////////////////////////////////////////////
  //////////////// read the file      //////////
  /////////////////////////////////////////////
  if(! file_length(prog_name,file_name, file_lines))
   {
     return 1;
   }
 start = new int [file_lines];
 end = new int [file_lines];
 power = new double [file_lines];
 
 if(! read_three_columns_file(prog_name, file_name, start,end,power,file_lines))
   {
     delete[] start;
     delete[] end;
     delete[] power;
     return 1;
   }

 if (with_s_opt==true) // the arg 2 and 3 were in standard deviation
   {
     mean_power=mean(file_lines,power);
     sd_power=standard_deviation(file_lines,power);
     threshold=mean_power+(threshold_sd*sd_power);
     limit=mean_power+(limit_sd*sd_power);
   }
 else // arg 2 and 3 were in value
   {
     threshold=threshold_sd;
     limit=limit_sd;
   }

 
 for (int i = 0; i < file_lines; i++)
   {
     if (power[i]>threshold)
       {
	 back=i;
	 forward=i;
	 // loop back until power drops below limit
	 while (back>0 && power[back]>limit)
	   {back--;}
	 if(power[back]<limit)
	   {back++;}
	 // loop forward until power drops below limit
	 while ( forward < file_lines-1 && power[forward] > limit)
	   {forward++;}
	 if(power[forward]<limit)
	   {forward--;}
	 

	 // get the peak power
	 if (with_p_opt==true)
	   {
	     
	     one_epoch=power+back;// set pointer to the current epoch
	     epoch_length=forward-back+1;
	     peak_power=find_max(epoch_length,one_epoch);
	     peak_index=back+find_max_index(epoch_length,one_epoch);
	     peak_time=start[peak_index]+((end[peak_index]-start[peak_index])/2);
	     cout << start[back] << " " 
		  << peak_time << " " 
		  << end[forward] << " " 
		  << peak_power << '\n';
	   }
	 else
	   {
	     cout << start[back] << " " << end[forward] << '\n';
	   }
	 
	 i=forward;
       }
   }
	 
 delete[] start;
 delete[] end;
 delete[] power;
 return 0;
}
