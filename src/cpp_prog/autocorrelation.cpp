/**************************************************************
Copyright (C) 2010 Kevin Allen
Source file: autocorrelation.cpp
Purpose: print the histogram data for the autocorrelation of all 
         or a list of cells
Arguments: res clu window_size_in_res num_bins_in_histo  [-c <list_cells>] [-i <intervals>] [-n] [-p][-s <sampling_rate>][-m]
Compile:g++ -Wall -g -o autocorrelation autocorrelation.cpp ../../lib/libelectro.a
std::cout  cell1 time count
Author:Kevin Allen
Date:2006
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
  int num_arg_needed=4; // required
  int non_opt_arguments; // given by the user
  char *prog_name=argv[0];
  bool with_c_opt=false; // flag
  bool with_i_opt=false; // flag
  bool with_n_opt=false; // flag
  bool with_p_opt=false; // flag
  bool with_s_opt=false; // flag
  bool with_m_opt=false; // flag
  bool with_f_opt=false; // flag
  bool with_F_opt=false; // flag
  bool with_C_opt=false; // flag
  string cell_file_name;
  string interval_file_name;
  int sampling_rate=20000;
  double smooth=3;
  int opt; // to get the option
  
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "fm:npc:i:s:CF")) != -1)
    {
      switch (opt)
	{
	case 'p': // probability histo
	  {
	    with_p_opt=true;
	    break;
	  }
	case 'n': // normalized histo
	  {
	    with_n_opt=true;
	    break;
	  }
	case  'c': // cell list
	  {
	    with_c_opt=true;
	    cell_file_name=optarg;
	    break;
	  }
	case 'i': // intervals
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
	  }
	case 's': // use ms instead of res value
	  {
	    with_s_opt=true;
	    sampling_rate=atoi(optarg);
	    break;
	  }
	case 'm': // smooth the output
	  {
	    with_m_opt=true;
	    smooth=atof(optarg);
	    break;
	  }
	case 'f': // print power spectrum instead of autocorrelation
	  {
	    with_f_opt=true;
	    break;
	  }
	case 'C': // cumulative distribution
	  {
	    with_C_opt=true;
	    break;
	  }
	case 'F': // only add first spike before and after for each spike
	  {
	    with_F_opt=true;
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
	   << " [-c <file_cell_list>][-i <fileintervals>] [-n] [-s <sampling_rate>][-p][-m <smooth>] resfile clufile window_size_in_res_value number_of_bins\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu 2000 40" << '\n';
      cerr << '\n';
      cerr <<"Option -c, then give the name of a file containing a list of cells\n";
      cerr <<"Option -i, then give the name of a file containing intervals\n";
      cerr <<"Option -n, then the output is normalised for each cell (1 = highest bin of auto)\n";
      cerr <<"Option -p, print the probability instead of spike counts\n";
      cerr <<"Option -s, use ms instead of res_values for arg 3 and for the output, give the sampling rate\n";
      cerr <<"Option -m, will smooth the histogram with gausian kernel\n";
      cerr <<"Option -f, print the power spectrum of the spike-time autocorrelation\n";
      cerr <<"Option -C, print the cumulative distribution of the spike-time autocorrelation\n";
      cerr <<"Option -F, only put the first spike before and after reference spike in the autocorrelation\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n"
	   <<"file_interval is a list of intervals with one interval per line, two integers seperated by space\n\n";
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
  int window_size_res;
  int num_data_points;
  sscanf(argv[optind+2], "%d", &window_size_res);
  if (with_s_opt==true)
    {// transform arg 3 from ms to res value
      window_size_res=(int)((double)window_size_res*(double)sampling_rate)/1000;
    }
  sscanf(argv[optind+3], "%d", &num_data_points);
  if (num_data_points%2)
    {
      cerr << prog_name << ": num_data_points arg needs to be an even number" << '\n';
      return(1);
    }

   // to get data form the files
  int* res;
  int* clu;
  int* cells; // store the clu no for pairs
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int* start_interval_index; // index of the first res value in the interval
  int* end_interval_index; // index of the last res value in the interval
  // to know number of lines in files
  int res_lines = 0;
  int clu_lines = 0;
  int cell_lines = 0;
  int interval_lines = 0;
  int num_cells = 0; // from the clu file first line
  // variables to do the autocorrelation histograms
  double* histo;
  double* one_histo;
  int histo_size; // for all the histo together
  double interval;
  // if power spectrum
  double* output_frequency;
  double* output_power;


  if(with_f_opt==true&& with_s_opt==false)
    {
      cerr <<prog_name <<": you need to give the sampling rate with -s if using -f\n";
      return 1;
    }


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
      end_interval[0] = res[res_lines-1] + 1; // get the largest res value and add 1 to analys all spikes
    }
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,interval_lines,start_interval,end_interval))
    {
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] start_interval;
      delete[] end_interval;
      return 1;
    }
  // get the index in the res file for the beginning and end of interval
  start_interval_index = new int[interval_lines];
  end_interval_index = new int[interval_lines];
  res_index_for_intervals(prog_name, 
			  interval_lines,
			  start_interval,
			  end_interval, 
			  res_lines, 
			  res,
			  start_interval_index,
			  end_interval_index);
   ///////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////////
  //// for each cell, create an histogram for autocorr          //
  ////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////////
  histo_size = num_data_points*cell_lines;
  histo = new double [histo_size];
  interval=window_size_res/num_data_points;
  
  //////////////////////////////////////////////
  /// for every cell find the cofiring events///
  //////////////////////////////////////////////
  for (int i = 0; i < cell_lines; i++)
    {
      one_histo=histo+(num_data_points*i);
      // for spike count histogram
      if (with_p_opt==false)
	{
	  
	  autocorrelation(cells[i], // cell of interest
			  clu,  
			  res, 
			  res_lines,
			  one_histo, // pointer to the histogram
			  num_data_points, // histo_size
			  window_size_res, // size of the window in res value
			  start_interval_index,
			  end_interval_index,
			  interval_lines,
			  with_F_opt);
	}
      // for probability histogram
      if (with_p_opt==true)
	{
	  probability_autocorrelation(cells[i], // cell of interest
				      clu,  
				      res, 
				      res_lines,
				      one_histo, // pointer to the histogram
				      num_data_points, // histo_size
				      window_size_res, // size of the window in res value
				      start_interval_index,
				      end_interval_index,
				      interval_lines,
				      with_F_opt);
	}
      // normalize the histogram if needed
      if (with_n_opt == true)
	{
	  normalization_histogram(one_histo,
				  num_data_points);
	}
      
      // smooth the histogram if needed
      if (with_m_opt==true)
	{
	  smooth_double_gaussian(prog_name,one_histo,num_data_points,smooth,-1);
	}
    }
  
  /// print the histogram
  if (with_s_opt == true)
    {
      interval= (double)interval/(double)sampling_rate*1000;
    }
  

  /// change autocorrelation to cumulative distribution from mid of autocorrelation
  if(with_C_opt)
    {
      for (int i = 0; i < cell_lines; i++)
	{
	  one_histo=histo+(num_data_points*i);
	  cumulative_autocorrelation(one_histo,num_data_points);
	}
    }


  if (with_f_opt==false)
    {
      for (int i = 0; i < cell_lines; i++)
	{
	  one_histo=histo+(num_data_points*i);
	  print_auto(cells[i],
		     one_histo,
		     num_data_points,
		     interval);
	}
    }
  if (with_f_opt)
    { // calculate the power spectrum of the autocorrelations
      int sampling_rate_histo=num_data_points/((double)window_size_res)*sampling_rate; 
      output_frequency = new double[num_data_points/2+1];
      output_power = new double[num_data_points/2+1];
      for (int i = 0; i < cell_lines; i++)
	{
	  one_histo=histo+(num_data_points*i);
	  power_spectrum_fftw(prog_name,one_histo,num_data_points,sampling_rate_histo,output_frequency,output_power);
	  for(int j = 1; j < num_data_points/2+1;j++)
	    {
	      cout << cells[i] << " " << output_frequency[j] << " " << output_power[j] << '\n';
	    }
	}
      delete[] output_frequency;
      delete[] output_power;
    }

  ////////////////// free memory /////////////////////////////
  delete[] res;
  delete[] clu;
  delete[] cells;
  delete[] start_interval;
  delete[] end_interval;
  delete[] start_interval_index;
  delete[] end_interval_index;
  delete[] histo;
  return 0;
}
