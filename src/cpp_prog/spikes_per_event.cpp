/**************************************************************
Copyright (C) 2010 Kevin Allen
Source file: spikes_per_events.cpp
Purpose: print the proportion of intervals with 1 to x spikes
  
Arguments: res clu interval_file [-c <list_cells>]

output:cell proportion_0_spike proportion_1_spike proportion_2_spikes etc

Date:2011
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
  int num_arg_needed=3; // required
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];
  bool with_c_opt=false; // flag
  bool with_i_opt=false; 
  bool with_m_opt=false;
  string cell_file_name;
  string interval_file_name;
  int max_spikes_per_event=10;
  int opt; // to get the option
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "i:c:m:")) != -1)
    {
      switch (opt)
	{
	case  'c': // cell list
	  {
	    with_c_opt=true;
	    cell_file_name=optarg;
	    break;
	  }
	case  'm': // cell list
	  {
	    with_m_opt=true;
	    max_spikes_per_event=atoi(optarg);
	    break;
	  }
	case 'i':
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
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
	   << " [-c <file_cell_list>] [-i <interval_file>] resfile clufile events_intervals\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu jc24-1404-0405.swr_int" << '\n';
      cerr << '\n';
      cerr <<"Option -c, then give the name of a file containing a list of cells\n";
      cerr <<"Option -i, then give intervals of time to work with\n";
      cerr <<"Option -m, then give the maximum number of spikes per event to be considered\n";
      cerr << "output: cellno propotion_0_spikes proportion_1_spikes proportion_2_spikes\n\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
	return (1);
    }
  
  if(max_spikes_per_event<=0)
    {
      cerr << prog_name << ": max_spikes_per_event should be larger than 0 but is " 
	   << max_spikes_per_event << '\n';
      return 1;
    }
  
  // get the required, non-option arguments
  string res_file_name = argv[optind];
  string clu_file_name =  argv[optind+1];
  string events_file_name = argv[optind+2];
  

  // to get data form the files
  int* res;
  int* clu;
  int* start_event;
  int* end_event;
  int* start_event_index;
  int* end_event_index;
  int* cells; // store the clu no for pairs
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int* start_interval_index; // index of the first res value in the interval
  int* end_interval_index; // index of the last res value in the interval
  // to know number of lines in files
  int res_lines = 0;
  int clu_lines = 0;
  int events_lines = 0;
  int interval_lines = 0;
  int cell_lines = 0;
  int num_cells = 0; // from the clu file first line


  // variables to do the autocorrelation histograms
  double* histo;
  double* one_histo;
  int histo_size; // for all the histo together
  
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
 
  start_event = new int[events_lines];
  end_event = new int[events_lines];
  if(!read_two_columns_file(prog_name, events_file_name, start_event,end_event, events_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] start_event;
      delete[] end_event;
      return 1;
    }

  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,events_lines,start_event,end_event))
    {
      delete[] res;
      delete[] clu;
      delete[] start_event;
      delete[] end_event;
      return 1;
    }
  // get the index in the res file for the beginning and end of interval
  start_event_index = new int[events_lines];
  end_event_index = new int[events_lines];
  if(! res_index_for_intervals(prog_name, 
			       events_lines,
			       start_event,
			       end_event, 
			       res_lines, 
			       res,
			       start_event_index,
			       end_event_index))
    {
      delete[] res;
      delete[] clu;
      delete[] start_event;
      delete[] end_event;
      delete[] start_event_index;
      delete[] end_event_index;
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
	  delete[] start_event;
	  delete[] end_event;
	  delete[] start_event_index;
	  delete[] end_event_index;
	  return 1;
	}
      cells = new  int[cell_lines];
      if(! read_one_column_file(prog_name,cell_file_name, cells, cell_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] start_event;
	  delete[] end_event;
	  delete[] cells;
	  delete[] start_event_index;
	  delete[] end_event_index;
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
	  delete[] start_event;
	  delete[] end_event;
	  delete[] cells;
	  delete[] start_event_index;
	  delete[] end_event_index;
	  return 1;
	}
      // get the data in the array res_data
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] start_event;
	  delete[] end_event;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] start_event_index;
	  delete[] end_event_index;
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
      delete[] start_event;
      delete[] end_event;
      delete[] cells;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_event_index;
      delete[] end_event_index;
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
      delete[] start_event;
      delete[] end_event;
      delete[] start_event_index;
      delete[] end_event_index;
      delete[] cells;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      return 1;
    }

  ///////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////////
  //// for each cell, create the graph        //
  ////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////////
  histo_size = (max_spikes_per_event+1)*cell_lines; // for each cell, from 0 to max_spikes_per_event
  histo = new double [histo_size];
  

  
  ///////////////////////////////////////////////////////////////////////
  /// for all the cells get the perievent graph ///
  //////////////////////////////////////////////////////////////////////
  if(probability_spikes_per_event(prog_name,
				  cells,
				  cell_lines,
				  clu,  
				  res,
				  res_lines,
				  start_event_index,
				  end_event_index,
				  events_lines,
				  histo, // pointer to the histograms
				  max_spikes_per_event, // will calculate from 0 to max_spikes_per_event
				  start_interval_index,
				  end_interval_index,
				  interval_lines)==1) // size of the window in res value
    {
      cerr << prog_name << ": problem in probability_spikes_per_event()\n";
      delete[] res;
      delete[] clu;
      delete[] start_event;
      delete[] end_event;
      delete[] start_event_index;
      delete[] end_event_index;
      delete[] cells;
      delete[] histo;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      return 1;
    }

  
  for (int i = 0; i < cell_lines; i++)
    {
      one_histo=histo+((max_spikes_per_event+1)*i);
      for (int j = 0; j < max_spikes_per_event+1; j++)
	{
	  cout << cells[i] << " " << j << " " << one_histo[j] << '\n';
	}

    }
  ////////////////// free memory /////////////////////////////
  delete[] res;
  delete[] clu;
  delete[] start_event;
  delete[] end_event;
  delete[] start_event_index;
  delete[] end_event_index;
  delete[] cells;
  delete[] histo;
  delete[] start_interval;
  delete[] end_interval;
  delete[] start_interval_index;
  delete[] end_interval_index;
  return 0;
}
