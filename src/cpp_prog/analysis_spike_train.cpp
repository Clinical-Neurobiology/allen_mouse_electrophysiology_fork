/**************************************************************
Copyright (C) 2013 Kevin Allen
Source file: analysis_spike_train.cpp
Purpose: print data relative to spike train within events that have
a start time (event_file) and duration (argument)

  
Arguments: res clu events event_duration_ms sampling_rate [-c <list_cells>] [-i <intervals>]
output:cell first_spike_jitter
Author:Kevin Allen
Date:2013
***************************************************************/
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
/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  // parce the arguments from the command line
  int num_arg_needed=5; // required
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];
  bool with_c_opt=false; // flag
  bool with_i_opt=false; 
  bool with_R_opt=false;
  string cell_file_name;
  string interval_file_name;
  int opt; // to get the option
  
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "i:c:R")) != -1)
    {
      switch (opt)
	{
	case  'c': // cell list
	  {
	    with_c_opt=true;
	    cell_file_name=optarg;
	    break;
	  }
	case 'i':
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
 	  }
	case 'R':
	  {
	    with_R_opt=true;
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
	   << " [-c <file_cell_list>] [-i <interval_list>] resfile clufile events event_duration_ms sampling_rate\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu events 40 20000" << '\n';
      cerr << '\n';
      cerr <<"events is a file containing the beginning of each event in res value\n";
      cerr <<"Option -c, then give the name of a file containing a list of cells\n";
      cerr <<"Option -i, then give intervals of time to work with\n";
      cerr <<"Option -R, will reset spikes within the event to random time values\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n";
      cerr << "output: cellno latency_first_spike_ms jitter_first_spike_ms number_first_spikes proportion_events_with_spike\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
	return (1);
    }

  // get the required, non-option arguments
  string res_file_name = argv[optind];
  string clu_file_name =  argv[optind+1];
  string events_file_name = argv[optind+2];
  double event_duration_ms;
  sscanf(argv[optind+3], "%lf", &event_duration_ms);
  int event_duration_res;
  int sampling_rate;
  sscanf(argv[optind+4], "%d", &sampling_rate);
  event_duration_res=(int)((double)event_duration_ms*(double)sampling_rate)/1000;  
  if (sampling_rate <=0)
    {
      cerr << prog_name << ": sampling rate should be larger than 0 Hz\n";
      cerr << "was " << sampling_rate << '\n';
      return(1);
    }
  if (event_duration_res<=0)
    {
      cerr << prog_name << ": event_duration_res should be larger than 0\n";
      cerr << "was " << event_duration_res << '\n';
      return(1);
    }
  

  //to get data form the files
   int* res;
   int* clu;
   int* events;
   int* cells; //store the clu no for pairs
   int* start_interval; //store the values from the interval file
   int* end_interval;
   int* start_interval_index;// index of the first res value in the interval
   int* end_interval_index;// index of the last res value in the interval
   //  to know number of lines in files
   int res_lines = 0;
   int clu_lines = 0;
   int events_lines = 0;
   int interval_lines = 0;
   int cell_lines = 0;
   int num_cells = 0; //from the clu file first line
   double* jitter_first_spike;
   int* number_first_spikes;
   double* latency_first_spike;
   double* proportion_events_with_spike;
  /////////////////////////////////////////////
  //////////////// read the res file//////////
  /////////////////////////////////////////////
  if(! file_length(prog_name,res_file_name, res_lines))
    {
      return 1;
    }
  res = new int [res_lines];
  if(! read_one_column_file(prog_name, res_file_name, res, res_lines))
    {
      delete[] res;
      return 1;
    }
  ////////////////////////////////////////////
  //////////////// read the clu file//////////
  ////////////////////////////////////////////
  if(! file_length(prog_name, clu_file_name, clu_lines))
    {
      delete[] res;
      return 1;
    }
  clu = new int[clu_lines-1];
  if(! read_clu_file(prog_name, clu_file_name, clu, clu_lines, num_cells))
    {
      delete[] res;
      delete[] clu;
      return 1;
    }
  ////////////////  check for length of clu and res files ///////////////
  if (res_lines != clu_lines -1)
    {
      cerr <<prog_name <<": problem with the length of " 
  	   << res_file_name << " and " << clu_file_name <<'\n';
      delete[] res;
      delete[] clu;
      return 1;
    }
  
  ///////////////////////////////////////////////////////////
  //////////////// read the events file if needed  //////////
  ///////////////////////////////////////////////////////////
  
  if(! file_length(prog_name, events_file_name, events_lines))
    {
      delete[] res;
      delete[] clu;
      return 1;
    }
  events = new int[events_lines];
  if(!read_one_column_file(prog_name, events_file_name, events, events_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] events;
      return 1;
    }
  
  ////////////////////////////////////////////////////////////
  //////////////// read the cell list file if needed//////////
  ////////////////////////////////////////////////////////////
  if (with_c_opt==true)
    {
      if(! file_length(prog_name,cell_file_name,cell_lines))
  	{
  	  delete[] res;
  	  delete[] clu;
  	  return 1;
  	}
      cells = new  int[cell_lines];
      if(! read_one_column_file(prog_name,cell_file_name, cells, cell_lines))
  	{
  	  delete[] res;
  	  delete[] clu;
  	  delete[] cells;
  	  return 1;
  	}
    }
  else // if the option cell list was not given, just create a list of all the cells in clu file
    {
      cell_lines = num_cells;
      cells = new int[cell_lines];
      for (int i = 0; i < num_cells; i++)
  	{
  	  cells[i]=i+1; // from 1 to num_cells
  	}
    }
  
  /////////////////////////////////////////////////
  //////////////// read the interval file//////////
  /////////////////////////////////////////////////
  if(with_i_opt==true)
    {
      if(! file_length(prog_name,interval_file_name, interval_lines))
  	{
  	  delete[] res;
  	  delete[] clu;
  	  delete[] events;
  	  delete[] cells;
  	  return 1;
  	}
      // get the data in the array res_data
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
  	{
  	  delete[] res;
  	  delete[] clu;
  	  delete[] events;
  	  delete[] cells;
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
      end_interval[0] = res[res_lines-1] + 1; // get the largest res value + 1
    }
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,interval_lines,start_interval,end_interval))
    {
      delete[] res;
      delete[] clu;
      delete[] events;
      delete[] cells;
      delete[] start_interval;
      delete[] end_interval;
      return 1;
    }
  // get the index in the res file for the beginning and end of interval
  start_interval_index = new int[interval_lines];
  end_interval_index = new int[interval_lines];
  if(! res_index_for_intervals(prog_name, 
  			       interval_lines,
  			       start_interval,
  			       end_interval, 
  			       res_lines, 
  			       res,
  			       start_interval_index,
  			       end_interval_index))
    {
      delete[] res;
      delete[] clu;
      delete[] events;
      delete[] cells;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      return 1;
    }

  // the spike that are outside the intervals should not be considered 
  set_res_outside_interval_to_minus_one(interval_lines, start_interval_index,end_interval_index,res_lines,res);

  jitter_first_spike = new double[cell_lines];
  number_first_spikes = new int[cell_lines];
  latency_first_spike = new double[cell_lines];
  proportion_events_with_spike = new double[cell_lines];
  if(with_R_opt==false)
    {
      if(jitter_first_spike_per_cell(prog_name,
				     cells,
				     cell_lines,
				     clu,  
				     res,
				     res_lines,
				     events,
				     events_lines,
				     event_duration_res,
				     start_interval,
				     end_interval,
				     interval_lines,
				     jitter_first_spike,
				     number_first_spikes,
				     latency_first_spike,
				     proportion_events_with_spike)==1)
 	{
	  cerr << prog_name << ": problem in jitter_first_spike_per_cell()\n";
	  delete[] res;
	  delete[] clu;
	  delete[] events;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] start_interval_index;
	  delete[] end_interval_index;
	  delete[] jitter_first_spike;
	  delete[] number_first_spikes;
	  delete[] latency_first_spike;
	  delete[] proportion_events_with_spike;
	  return 1;
 	}
    }
  if(with_R_opt==true)
    {
      if(jitter_first_spike_per_cell_random(prog_name,
				     cells,
				     cell_lines,
				     clu,  
				     res,
				     res_lines,
				     events,
				     events_lines,
				     event_duration_res,
				     start_interval,
				     end_interval,
				     interval_lines,
				     jitter_first_spike,
				     number_first_spikes,
				     latency_first_spike,
				     proportion_events_with_spike)==1)
 	{
	  cerr << prog_name << ": problem in jitter_first_spike_per_cell_random()\n";
	  delete[] res;
	  delete[] clu;
	  delete[] events;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] start_interval_index;
	  delete[] end_interval_index;
	  delete[] jitter_first_spike;
	  delete[] number_first_spikes;
	  delete[] latency_first_spike;
	  delete[] proportion_events_with_spike;
	  return 1;
 	}
    }


  // print the output
  for(int i = 0 ; i < cell_lines;i++)
    {
      cout << cells[i] << " " << latency_first_spike[i]/sampling_rate*1000 << " " << jitter_first_spike[i]/sampling_rate*1000 << " "  << number_first_spikes[i] << " " << proportion_events_with_spike[i] <<  "\n";
    }

   delete[] res;
   delete[] clu;
   delete[] events;
   delete[] cells;
   delete[] start_interval;
   delete[] end_interval;
   delete[] start_interval_index;
   delete[] end_interval_index;
   delete[] jitter_first_spike;
   delete[] number_first_spikes;
   delete[] latency_first_spike;
   delete[] proportion_events_with_spike;
   return 0;
}
