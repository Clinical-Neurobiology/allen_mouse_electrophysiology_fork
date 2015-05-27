/**************************************************************
Copyright (C) 2010 Kevin Allen
phase_histogram
Purpose:output the phase histogram of the spikes of cell
Arguments: [-c <cell_list_file>] [-i <file_with_intervals>] [-d <deg_per_bin> ] [-r <histo_repetition>] [-p ] resfile clufile phase_intervals
Output: clu bin num_spikes
Compile:g++ -Wall -g -o phase_histograms phase_histograms.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:17.09.2008
***************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <unistd.h> // gnu c library
#include <math.h>
#include "libelectro.h"
#include "../../config.h"
using namespace std;

/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  string prog_name=argv[0];
  // flags for options
  bool with_c_opt= false;
  bool with_i_opt=false;
  bool with_s_opt=false;
  bool with_b_opt=false;
  bool with_r_opt=false;
  bool with_n_opt=false;
  bool with_p_opt=false;
  // variables necessary to get the option argument
  int num_arg_needed=3;
  int non_opt_arguments; // given by the user
  string cell_file_name; // list of cells
  string interval_file_name; // list of intervals
  int smoothing_factor_opt;
  int deg_per_bin_opt;
  int num_repetitions_opt;
  double max_jitter_ms=0;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "c:i:s:b:r:np")) != -1)
    {
      switch (opt)
	{
	case 'p':
	  {
	    with_p_opt=true;
	    break;
	  }
	case  'c':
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
	case 's':
	  {
	    with_s_opt=true;
	    smoothing_factor_opt=atoi(optarg);
	    break;
	  }
	case 'b':
	  {
	    with_b_opt=true;
	    deg_per_bin_opt=atoi(optarg);
	    break;
	  }
	case 'r':
	  {
	    with_r_opt=true;
	    num_repetitions_opt=atoi(optarg);
	    break;
	  }
	case 'n': // normalized histo
	  {
	    with_n_opt=true;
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
      cerr << prog_name<< " resfile clufile cycle_interval_file [-c <file_cell_list>][-i <fileintervals>][-s <smoothing_factor>][-b <degrees_per_bin>][-r<repetitions_histo>][-n][-p]\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu cycle_interval_file" << '\n';
      cerr << '\n';
      cerr <<" option -c, then give the name of a file with a list of cells\n";
      cerr <<" option -i, then give the name of a file with a list of intervals\n";
    
      cerr <<" option -s, then give the smoothing factor (in bins)\n";
      cerr <<" option -b, then give the number of degrees per bin\n";
      cerr <<" option -r, then give the number of repetions of output\n";
      cerr <<" option -n, then will normalize your histo to 1\n";
      cerr <<" option -p, then will output the probability histogram\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n"
	   <<"file_interfal is a list of intervals with one interval per line, two integers seperated by space\n\n";
      cerr << "output: cellno bin num_spikes\n\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }

  string res_file_name;
  string clu_file_name; 
  string cycle_file_name;
  int smoothing_factor;
  int pixels_per_bin; // should be changed to deg_per_bin
  int num_repetitions;
  if( with_s_opt==true)
    {smoothing_factor=smoothing_factor_opt;}
  else 
    {smoothing_factor=0;} // default value
  if (with_b_opt==true)
    {pixels_per_bin=deg_per_bin_opt;}
  else 
    {pixels_per_bin=5;} // default value
  if (with_r_opt==true)
    {num_repetitions=num_repetitions_opt;}
  else
    {
      num_repetitions=1;
    }

  res_file_name = argv[optind];
  clu_file_name = argv[optind+1];
  cycle_file_name = argv[optind+2];
  
  int num_cells; // from the clu file
  int* res;
  int* clu;
  int* cells;
  int* cycle_1;
  int* cycle_2;
  int* cycle_3;
  int* cycle_4;
  int* cycle_5;
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int* start_interval_index; // index of the first res value in the interval
  int* end_interval_index; // index of the last res value in the interval
 
  int res_lines = 0;
  int clu_lines = 0;
  int cell_lines = 0;
  int cycle_lines = 0;
  int interval_lines = 0;
  // for the histogram ouput 
  int cycle_file_num_columns;
  
  
  double* histo; // for all histo, double if want to smooth
  double* one_histo; // pointer to one histo
  double* n_histo;
  double* one_n_histo;
  int cycle_range=360; // degree per cycle
  int num_bins; // in one histograms
  int histo_size; // all histograms together


 //////////////////////////////////////////////////////////////
 /////////////// file loading section /////////////////////////
 //////////////////////////////////////////////////////////////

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
      if(! file_length(prog_name,cell_file_name, cell_lines))
	{
	  delete[] res;
	  delete[] clu;
	  return 1;
	}
      cells = new  int[cell_lines];
      if(! read_one_column_file(prog_name, cell_file_name, cells, cell_lines))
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
       cerr << prog_name << ": problem with chronology of the intervals\n"
	    << "consider using sort to sort your intervals \n";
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
  if(!res_index_for_intervals(prog_name, 
			      interval_lines,
			      start_interval,
			      end_interval, 
			      res_lines, 
			      res,
			      start_interval_index,
			      end_interval_index))
    {
      cerr << prog_name << ": problem with function res_index_for_intervals\n";
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      return 1;
    }
 
 
  ////////////////////////////////////////////////////////////
  ////   cycle file in memory                         /////
  ////////////////////////////////////////////////////////////
  if(! file_length(prog_name,cycle_file_name, cycle_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] start_interval;
      delete[] start_interval_index;
      delete[] end_interval;
      delete[] end_interval_index;
      return 1;
    }
  if (! file_num_columns(prog_name,cycle_file_name,cycle_file_num_columns))
    {   
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] start_interval;
      delete[] start_interval_index;
      delete[] end_interval;
      delete[] end_interval_index;
    }
  if (cycle_file_num_columns!=2&& cycle_file_num_columns!=5)
    {
      cerr << prog_name << " need cycle files with 2 or 5 columns, not " << cycle_file_num_columns << '\n';
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] start_interval;
      delete[] start_interval_index;
      delete[] end_interval;
      delete[] end_interval_index;
      return 1;
    }
  if (cycle_file_num_columns==2)
    {
      
      // get the data in the array whl_data
      cycle_1 = new int[cycle_lines];
      cycle_5 = new int[cycle_lines];
      if(! read_two_columns_file(prog_name, cycle_file_name, cycle_1, cycle_5, cycle_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] start_interval_index;
	  delete[] end_interval_index;
	  delete[] cycle_1;
	  delete[] cycle_5;
	  return 1;
	}
      // make sure the intervals are sorted chronologically
      if(! check_interval_chronology(prog_name,cycle_lines,cycle_1,cycle_5))
	{
	  cerr << prog_name << ": problem with chronology of the intervals\n"
	       << "consider using sort to sort your intervals \n";
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] start_interval_index;
	  delete[] end_interval_index;
	  delete[] cycle_1;
	  delete[] cycle_5;
	  return 1;
	}
    }
  if (cycle_file_num_columns==5)
    {
      // get the data in the array whl_data
      cycle_1 = new int[cycle_lines];
      cycle_2 = new int[cycle_lines];
      cycle_3 = new int[cycle_lines];
      cycle_4 = new int[cycle_lines];
      cycle_5 = new int[cycle_lines];
      if(! read_five_columns_file(prog_name, cycle_file_name, cycle_1, cycle_2, cycle_3, cycle_4,cycle_5, cycle_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] start_interval_index;
	  delete[] end_interval_index;
	  delete[] cycle_1;
	  delete[] cycle_2;
	  delete[] cycle_3;
	  delete[] cycle_4;
	  delete[] cycle_5;
	  return 1;
	}
      // make sure the intervals are sorted chronologically
      if(!check_interval_chronology(prog_name,cycle_lines,cycle_1,cycle_2,cycle_3,cycle_4,cycle_5))
	{
	  cerr << prog_name << ": problem with chronology of the cycles\n"
	       << "consider using sort to sort your cycles \n";
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] start_interval_index;
	  delete[] end_interval_index;
	  delete[] cycle_1;
	  delete[] cycle_2;
	  delete[] cycle_3;
	  delete[] cycle_4;
	  delete[] cycle_5;
	  return 1;
	}
    }


  

  ////////////////////////////////////////////
  // create the histograms for the output   //
  ////////////////////////////////////////////
  if (cycle_range%pixels_per_bin!=0)
    {
      cerr << prog_name << ": 360/" << pixels_per_bin << " is not an integer\n";
      while(cycle_range%pixels_per_bin!=0)
	{pixels_per_bin++;}
      cerr << "deg_per_bin adjusted to "<< pixels_per_bin << '\n'; 
    } 
  num_bins=cycle_range*num_repetitions/pixels_per_bin;
  histo_size=num_bins*num_cells; // for all cells in clu
  histo= new double [histo_size];
  set_array_to_value(histo,histo_size,0);
  if (with_n_opt == true)
    {
      n_histo= new double [histo_size];
    }
  ///////////////////////////////////////////////////////////////////////
  //// if using intervals, set the res values outside intervals to -1 ////
  ///////////////////////////////////////////////////////////////////////
  if (with_i_opt==true)
    {
      set_res_outside_interval_to_minus_one(interval_lines,
					    start_interval_index,
					    end_interval_index,
					    res_lines,
					    res);
    }
  //////////////////////////////////////////////////////////////////
  //////////fill the histogram    //////////////////////////////////
  //////////////////////////////////////////////////////////////////
  if (with_p_opt==false)
    { // make the histo with count
      if (cycle_file_num_columns==2)
	{
	  make_phase_histograms_all_cells(prog_name,
					  res,
					  clu,
					  res_lines,
					  cycle_1,
					  cycle_5,
					  cycle_lines,
					  histo,
					  histo_size,
					  num_cells,
					  num_bins,
					  cycle_range,
					  num_repetitions);
	}
      if (cycle_file_num_columns==5)
	{
	  
make_phase_histograms_all_cells(prog_name,
					  res,
					  clu,
					  res_lines,
					  cycle_1,
					  cycle_2,
					  cycle_3,
					  cycle_4,
					  cycle_5,
					  cycle_lines,
					  histo,
					  histo_size,
					  num_cells,
					  num_bins,
					  cycle_range,
					  num_repetitions);
	}
    }
  if (with_p_opt==true)
    { // make the histo with probability
      if (cycle_file_num_columns==2)
	{
	  make_phase_histograms_all_cells_probability(prog_name,
						      res,
						      clu,
						      res_lines,
						      cycle_1,
						      cycle_5,
						      cycle_lines,
						      histo,
						      histo_size,
						      num_cells,
						      num_bins,
						      cycle_range,
						      num_repetitions,
						      start_interval,
						      end_interval,
						      interval_lines);
	}
       if (cycle_file_num_columns==5)
	{
	  make_phase_histograms_all_cells_probability(prog_name,
						      res,
						      clu,
						      res_lines,
						      cycle_1,
						      cycle_2,
						      cycle_3,
						      cycle_4,
						      cycle_5,
						      cycle_lines,
						      histo,
						      histo_size,
						      num_cells,
						      num_bins,
						      cycle_range,
						      num_repetitions,
						      start_interval,
						      end_interval,
						      interval_lines);
	}
    }
  // smooth
  if (with_s_opt == true)
    {
      for (int i = 0; i < num_cells; i++)
	{   
	  one_histo = histo + (i*num_bins);
	  smooth_double_gaussian(prog_name,one_histo,num_bins, smoothing_factor,-1);
	}
    }
  // normalize to 1
  if (with_n_opt == true)
    {
      for (int i = 0; i < num_cells; i++)
	{  
	  one_histo=histo+(i*num_bins);
	  one_n_histo=n_histo+(i*num_bins);
	  normalization_histogram(one_histo,
				  one_n_histo,
				  num_bins);
	}
    }
  
  
  /////////////////////////////////////
  // print the results               //
  /////////////////////////////////////
  for (int h = 0; h < cell_lines; h++)
    {
      if (with_n_opt==false)
	{
	  for(int k = 0; k < num_bins; k++)
	    {
	      cout << cells[h] << " " 
		   << pixels_per_bin*k << " " <<  histo[num_bins*(cells[h]-1)+k] 
		   << '\n';
	    }
	}
      if (with_n_opt==true)
	{
	   for(int k = 0; k < num_bins; k++)
	    {
	      cout << cells[h] << " " 
		   << pixels_per_bin*k << " " << n_histo[num_bins*(cells[h]-1)+k] 
		   << '\n';
	    }
	}
    }

  ////////////////// free memory /////////////////////////////
  delete[] histo;
  delete[] res;
  delete[] clu;
  delete[] cells;
  delete[] cycle_1;
  delete[] cycle_5;
  if (cycle_file_num_columns==5)
    {
      delete[] cycle_2;
      delete[] cycle_3;
      delete[] cycle_4;
    }
  delete[] start_interval;
  delete[] end_interval;
  delete[] start_interval_index;
  delete[] end_interval_index;
  return 0;
}
