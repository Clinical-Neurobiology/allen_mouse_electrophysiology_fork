/**************************************************************
Copyright (C) 2010 Kevin Allen
Source file: crosscorrelation_events.cpp
Purpose: print the histogram data for the crosscorrelation for 
         cell firing and a list of time_stamps
  
Arguments: res clu events window_size_in_res num_bins_in_histo [-c <list_cells>] [-s <sampling_rate>] [-f]
Compile:g++ -Wall -g -o crosscorrelation_events crosscorrelation_events.cpp ../../lib/libelectro.a
output:cell time count
Author:Kevin Allen
Date:2009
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
  bool with_s_opt=false;
  bool with_f_opt=false;
  bool with_i_opt=false; 
  bool with_F_opt=false;
  bool with_m_opt=false;
  int sampling_rate=20000;
  double smooth=0;
  string cell_file_name;
  string interval_file_name;
  int opt; // to get the option
  
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "i:c:s:fm:F")) != -1)
    {
      switch (opt)
	{
	case  'c': // cell list
	  {
	    with_c_opt=true;
	    cell_file_name=optarg;
	    break;
	  }
	case 's':
	  {
	    with_s_opt=true;
	    sampling_rate=atoi(optarg);
	    break;
	  }
	case 'm':
	  {
	    with_m_opt=true;
	    smooth=atof(optarg);
	    break;
	  }
	case 'f':
	  {
	    with_f_opt=true;
	    break;
	  }
	case 'F':
	  {
	    with_F_opt=true;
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
	   << " [-c <file_cell_list>] resfile clufile events window_size_in_res_value number_of_bins\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu jc24-1404-0405.swr_peak 2000 40" << '\n';
      cerr << '\n';
      cerr <<"Option -c, then give the name of a file containing a list of cells\n";
      cerr <<"Option -s, use ms instead of res_values for arg 4 and for the output, give the sampling rate\n";
      cerr <<"Option -m, then give the smoothing factor (standard deviation of kernel\n";
      cerr <<"Option -f, print the firing rate instead of count, need to be used with -s opt\n";
      cerr <<"Option -i, then give intervals of time to work with\n";
      cerr <<"Option -F, only consider the first spike in each event\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n";
      cerr << "output: cellno time count\n\n";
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
  int window_size_res;
  int data_point;
  sscanf(argv[optind+3], "%d", &window_size_res);
  if (with_s_opt==true)
    {// transform arg 3 from ms to res value
      window_size_res=(int)((double)window_size_res*(double)sampling_rate)/1000;
    }
  sscanf(argv[optind+4], "%d", &data_point);
  if (data_point%2)
    {
      cerr << prog_name << ": data_point arg needs to be an even number" << '\n';
      return(1);
    }
  if (with_f_opt==true && with_s_opt==false)
    {
      cerr << prog_name << ": the -f option needs to be used with the -s option" << '\n';
      return(1);
    }
  if (sampling_rate <=0)
    {
      cerr << prog_name << ": sampling rate should be larger than 0 Hz\n";
      cerr << "was " << sampling_rate << '\n';
      return(1);
    }
  if (window_size_res<=0)
    {
      cerr << prog_name << ": window_size_res should be larger than 0\n";
      cerr << "was " << window_size_res << '\n';
      return(1);
    }
  if (data_point<=0)
    {
      cerr << prog_name << ": data_point should be at least 1\n";
      cerr << "was " << data_point << '\n';
      return(1);
    }

  // to get data form the files
  int* res;
  int* clu;
  int* events;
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
  double interval;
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

  ///////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////////
  //// for each cell, create an histogram for autocorr          //
  ////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////////
  histo_size = data_point*cell_lines;
  histo = new double [histo_size];
  interval=window_size_res/data_point;
  if (with_s_opt == true)
    { // that is for printing the histo, if ms instead of res values
      interval= (double)interval/(double)sampling_rate*1000;
    }

  /////////////////////////////////////////////////
  /// for all the cells get the perievent graph ///
  /////////////////////////////////////////////////
  if (with_f_opt==false&&with_F_opt==false)
    {
      if (cross_correlation_events(prog_name,
				   cells,
				   cell_lines,
				   clu,  
				   res,
				   res_lines,
				   events,
				   events_lines,
				   histo, // pointer to the histograms
				   data_point, // histo_size(one_histo size)
				   window_size_res,
				   start_interval_index,
				   end_interval_index,
				   interval_lines)==1) // size of the window in res value
	{
	  cerr << prog_name << ": problem in cross_correlation_events()\n";
	  delete[] res;
	  delete[] clu;
	  delete[] events;
	  delete[] cells;
	  delete[] histo;
	  return 1;
	}
    }
  if (with_f_opt==true&&with_F_opt==false)
    {
      if(cross_correlation_events_firing_rate(prog_name,
					      cells,
					      cell_lines,
					      clu,  
					      res,
					      res_lines,
					      events,
					      events_lines,
					      histo, // pointer to the histograms
					      data_point, // histo_size(one_histo size)
					      window_size_res,// size of the window in res value
					      sampling_rate,
					      start_interval_index,
					      end_interval_index,
					      start_interval,
					      end_interval,
					      interval_lines)==1)
	{
	  cerr << prog_name << ": problem in cross_correlation_events_firing_rate()\n";
	  delete[] res;
	  delete[] clu;
	  delete[] events;
	  delete[] cells;
	  delete[] histo;
	  return 1;
	} 
    }
  if(with_F_opt)
    { // only consider first spikes in the second half of time window
      if(cross_correlation_events_first_spike(prog_name,
				   cells,
				   cell_lines,
				   clu,  
				   res,
				   res_lines,
				   events,
				   events_lines,
				   histo, // pointer to the histograms
				   data_point, // histo_size(one_histo size)
				   window_size_res,
				   start_interval_index,
				   end_interval_index,
				   interval_lines)==1) // size of the window in res value
	{
	  cerr << prog_name << ": problem in cross_correlation_events()\n";
	  delete[] res;
	  delete[] clu;
	  delete[] events;
	  delete[] cells;
	  delete[] histo;
	  return 1;
	}
    }

  
  for (int i = 0; i < cell_lines; i++)
    {
      one_histo=histo+(data_point*i);
      
      if (with_m_opt) // smooth the histogram
	{
	  smooth_double_gaussian(prog_name,one_histo, data_point,smooth, -1);
	}
      print_auto(cells[i],
		 one_histo,
		 data_point,
		 interval);
    }
  ////////////////// free memory /////////////////////////////
  delete[] res;
  delete[] clu;
  delete[] events;
  delete[] cells;
  delete[] histo;
  return 0;
}
