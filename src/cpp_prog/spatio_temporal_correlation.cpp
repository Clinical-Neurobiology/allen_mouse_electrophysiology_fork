/**************************************************************
spatio_temporal_correlation
Purpose:output the spatio-temporal correlation of cells
         via the std::cout
Arguments:resfile clufile whl_lin phase_intervals [-c <cell_list_file>] [-i <file_with_intervals>]
Output:clu x phase firing_rate
Compile:g++ -Wall -g -o spatio_temporal_correlation spatio_temporal_correlation.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:11-09-2008
***************************************************************/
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
  // parce the arguments from the command line
  int num_arg_needed=4;
  int non_opt_arguments; // given by the user
  bool with_c_opt= false;
  bool with_i_opt=false;
  string cell_file_name; //list file name
  string interval_file_name; //interval file name
  int opt; // to get the option
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "c:i:")) != -1)
    {
      switch (opt)
	{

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
      cerr << prog_name<< "resfile clufile whl_lin cycle_interval_file " 
	   << "[-c <file_cell_list>][-i <fileintervals>] [-s <smoothing_factor> <\n";
      cerr <<"Here is an example: "<< prog_name 
	   << " jc24-1404-0405.res jc24-1404-0405.clu whl_lin cycle_interval_file" << '\n';
      cerr << '\n';
      cerr <<"if you have option -c, then give the name of a file with a list of cells\n";
      cerr <<"if you have option -i, then give the name of a file with a list of intervals\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n"
	   <<"file_interfal is a list of intervals with one interval per line, two integers seperated by space\n\n";
      cerr << "output: cluno r r*r n p\n\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }

  string res_file_name = argv[optind];
  string clu_file_name = argv[optind+1];
  string whl_file_name = argv[optind+2];
  string cycle_file_name = argv[optind+3];
  
   
  // variables to store the data
  int* res;
  int* clu;
  double* x_whl;
  int* cells;
  double* x_spike;
  double* deg_spike;
  int* beg_cycle;
  int* end_cycle;
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int* start_interval_index; // index of the first res value in the interval
  int* end_interval_index; // index of the last res value in the interval
  double* results;
  
  int results_per_cell=6; 
  int num_cells = 0; // from clu
  int res_lines = 0;
  int clu_lines = 0;
  int whl_lines = 0;
  int cell_lines = 0;
  int cycle_lines = 0;
  int interval_lines = 0;
 
  // sampling rate variable
  int res_samples_per_whl_sample=512; // relative to res sampling
  // 512 samples per frame, 20 samples per ms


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

 ////////////////////////////////////////////////
 /////////////// read the whl file /////////////
 ////////////////////////////////////////////////
 if(! file_length(prog_name,whl_file_name, whl_lines))
   {
     delete[] res;
     delete[] clu;
     return 1;
   }
 x_whl = new double[whl_lines];
 if(! read_one_column_file(prog_name, whl_file_name, x_whl, whl_lines))
   {
     delete[] res;
     delete[] clu;
     delete[] x_whl;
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
  res_index_for_intervals(prog_name, 
			  interval_lines,
			  start_interval,
			  end_interval, 
			  res_lines, 
			  res,
			  start_interval_index,
			  end_interval_index);
 
 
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
  
  // get the data in the array whl_data
  beg_cycle = new int[cycle_lines];
  end_cycle = new int[cycle_lines];
  if(! read_two_columns_file(prog_name, cycle_file_name, beg_cycle, end_cycle, cycle_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      delete[] beg_cycle;
      delete[] end_cycle;
      return 1;
    }
  
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,cycle_lines,beg_cycle,end_cycle))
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
      delete[] beg_cycle;
      delete[] end_cycle;
      return 1;
    }


 ///////////////////////////////////////////////////////////////////////
 //// if using intervals, set the clu values outside intervals to -1 ////
 ///////////////////////////////////////////////////////////////////////
  if (with_i_opt==true)
    {
      set_res_outside_interval_to_minus_one(interval_lines,
					    start_interval_index,
					    end_interval_index,
					    res_lines,
					    res);
    }
 

  //////////////////////////////////////////////////////////
  ///          get the x position of every spikes  ///          
  //////////////////////////////////////////////////////////
  x_spike = new double[res_lines];
  spike_position(prog_name,
		 x_whl,
		 whl_lines,
		 res,
		 res_lines,
		 x_spike,
		 res_samples_per_whl_sample);
  
  /////////////////////////////////////////////////////////
  ///        get the phase of every spikes              ///
  /////////////////////////////////////////////////////////
  
  deg_spike = new double[res_lines];
  spike_phase(prog_name,
	      beg_cycle,
	      end_cycle,
	      cycle_lines,
	      res,
	      res_lines,
	      deg_spike);



  results= new double [cell_lines*results_per_cell];
  linear_circular_correlation_spikes(prog_name,
				     x_spike, // linear data
				     deg_spike,
				     clu, // clu id 
				     res_lines,
				     cells, // cell id
				     cell_lines,
				     -1,
				     results);
  for (int i = 0; i < cell_lines; i++)
    {
      
      cout << cells[i];
      for (int j = 0; j < 4; j++) // for r r*r n p
	{
	  cout << " " << results[(i*results_per_cell)+j] ;
	}
      cout << '\n';
    }

  
  /////////////////////////////////////////////
  ///// print the maps to the std::cout ///////
  /////////////////////////////////////////////


  delete[] res; 
  delete[] clu;
  delete[] x_whl;
  delete[] x_spike;
  delete[] cells;
  delete[] start_interval;
  delete[] end_interval;
  delete[] start_interval_index;
  delete[] end_interval_index;
  delete[] results;
  return 0;

}
