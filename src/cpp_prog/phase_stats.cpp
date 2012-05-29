/**************************************************************
Copyright (C) 2010 Kevin Allen
phase_stats
Purpose:output the phase stats for the spikes of cells
Arguments: [-c <cell_list_file>] [-i <file_with_intervals>] [-p whl_file] [-o print_spike_phase] resfile clufile phase_intervals [-d <num_bootstrapping>]
Output: clu num_spikes_in_cycle circ_mean vector_length rayleigh_p
Compile:g++ -Wall -g -o phase_stats phase_stats.cpp ../../lib/libelectro.a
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
  bool with_p_opt=false;
  bool with_o_opt=false;
  bool with_d_opt=false; // number of bootstrapping in the bootstrapping method to know if unimodal
  // variables necessary to get the option argument
  int num_arg_needed=3;
  int non_opt_arguments; // given by the user
  string cell_file_name; // list of cells
  string interval_file_name; // list of intervals
  string whl_file_name; // file with the position
  int num_bootsrappings=500; // for the bootstrapping method to show that not unimodal sample
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "oc:i:p:d:")) != -1)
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
	case 'p':
	  {
	    with_p_opt=true;
	    whl_file_name=optarg;
	    break;
	  }
	case 'o':
	  {
	    with_o_opt=true;
	    break;
	  }
	case 'd':
	  {
	    with_d_opt=true;
	    num_bootsrappings=atoi(optarg);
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
      cerr << prog_name<< "resfile clufile cycle_interval_file  [-c <file_cell_list>][-i <fileintervals>] [-p <whl_file_lin>\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu cycle_interval_file" << '\n';
      cerr << '\n';
      cerr <<"option -c, then give the name of a file with a list of cells\n";
      cerr <<"option -i, then give the name of a file with a list of intervals\n";
      cerr <<"option -p, then give the name of a file with linear position\n";
      cerr <<"option -o, then will output the phase of each spike of the res file\n";
      cerr <<"option -d, then give the number of bootsrapping cycles and it will do the bootstrapping method to know if the sample is unimodal\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n"
	   <<"file_interfal is a list of intervals with one interval per line, two integers seperated by space\n\n";
      cerr << "output: cellno n circular_mean vector_length p_rayleigh\n\n";
      cerr << "output with -d: cellno n circular_mean vector_length p_rayleigh p_bootsrapping\n\n";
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
  res_file_name = argv[optind];
  clu_file_name = argv[optind+1];
  cycle_file_name = argv[optind+2];
  int num_cells; // from the clu file
  int* res;
  int* clu;
  int* cells;
  double* whl;
  double* x;
  int* cycle_1;
  int* cycle_2;
  int* cycle_3;
  int* cycle_4;
  int* cycle_5;
  int cycle_file_num_columns;
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int* start_interval_index; // index of the first res value in the interval
  int* end_interval_index; // index of the last res value in the interval
  double* deg_spike; // phase of all spikes

  // for circular statistics
  double* mean_direction;
  double* mean_vector_length;
  int* circ_n;
  double* std; // standard deviation
  double* rayleigh_p; // p value
  double* bootstrap_p; // p value 
  double* bootstrap_z; // z value
  int res_lines = 0;
  int clu_lines = 0;
  int cell_lines = 0;
  int cycle_lines = 0;
  int interval_lines = 0;
  int whl_lines;
  int res_samples_per_whl_sample=512;
  if (num_bootsrappings<10)
    {
      cerr << prog_name << "\n"
	   << "num_bootsrappings <=10, num_bootsrappings = " << num_bootsrappings << '\n';
      return 1;
    }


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
  /////////////////////////////////
  /// read the whl file if needed
  /////////////////////////////////
  if(with_p_opt==true)
    {
      if(! file_length(prog_name,whl_file_name, whl_lines))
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
      whl = new  double[whl_lines];
      if(! read_one_column_file(prog_name, whl_file_name, whl, whl_lines))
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
  ///////////////////////////////////////////////
  /// if needed get the position of each spikes
  //////////////////////////////////////////////
  x = new double [res_lines];
  if(with_p_opt==true)
    {
      spike_position(prog_name,
		     whl,
		     whl_lines,
		     res,
		     res_lines,
		     x,
		     res_samples_per_whl_sample);
    }
   
  ////////////////////////////////////////////////////////////////////////
  /// get the phase of all the spikes                                  ///
  ////////////////////////////////////////////////////////////////////////
  deg_spike = new double[res_lines];
  if (cycle_file_num_columns==2)
    {  spike_phase(prog_name,
		   cycle_1,
		   cycle_5,
		   cycle_lines,
		   res,
		   res_lines,
		   deg_spike);
    }
  if (cycle_file_num_columns==5)
    {
      spike_phase(prog_name,
		  cycle_1,
		  cycle_2,
		  cycle_3,
		  cycle_4,
		  cycle_5,
		  cycle_lines,
		  res,
		  res_lines,
		  deg_spike);
    }
  ////////////////////////////////////////////////////////////////////////
  /// if needed set all phase with -1 as position to -1                ///
  ////////////////////////////////////////////////////////////////////////
  if(with_p_opt)
    {
      for (int i =0; i < res_lines; i++)
	{
	  if(x[i]==-1)
	    {deg_spike[i]=-1;}
	}
    }
  ////////////////////////////////////////////////////////
  // get the circular mean for all cells in clu file  ////
  ////////////////////////////////////////////////////////
  // do that for all cells
  mean_direction= new double [num_cells];
  mean_vector_length= new double [num_cells];
  circ_n = new int [num_cells];
  std = new double [num_cells]; // standard deviation
  rayleigh_p = new double [num_cells]; // p value
  bootstrap_p = new double [num_cells]; // p for bootstrapping measure
  bootstrap_z = new double [num_cells]; // z score for bootstrapping measure
  circ_stats_spikes(prog_name,
		    deg_spike,
		    clu,
		    res_lines,
		    circ_n,
		    mean_direction,
		    mean_vector_length,
		    std,
		    rayleigh_p,
		    num_cells);

  ///////////////////////////////////////////////////////////
  /// do the bootstrapping method to know if the samples ////
  /// were taken from a unimodal distribution            ////
  ///////////////////////////////////////////////////////////
  // do that for all cells
  if (with_d_opt)
    {
      
      bootstrap_multimodal_circular(prog_name,
				    deg_spike,
				    clu,
				    res_lines,
				    num_cells,
				    1,// number of modes of null hypothesis
				    num_bootsrappings,
				    bootstrap_p,
				    bootstrap_z,
				    cells, // list of cells of interest
				    cell_lines); // how many cells of interest
				    
    }
  /////////////////////////////////////
  // print the results               //
  /////////////////////////////////////
  if (with_o_opt==false)
    {
      for (int i = 0; i < cell_lines; i++) // only print the selected cells
	{
	  cout << cells[i] << " " 
	       << circ_n[cells[i]-1] << " " 
	       << mean_direction[cells[i]-1] << " " 
	       << mean_vector_length[cells[i]-1] << " " 
	       << rayleigh_p[cells[i]-1];
	  if (with_d_opt)
	    {
	      cout << " " << bootstrap_p[cells[i]-1] << " " << bootstrap_z[cells[i]-1] << '\n';
	    }
	  else
	    { cout << '\n';
	    }
	}
    }
  if (with_o_opt==true)
    {
      for(int i = 0; i < res_lines; i++)
	{
	  cout << deg_spike[i] << '\n';
	}
    }

  ////////////////// free memory /////////////////////////////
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
  delete[] mean_direction;
  delete[] mean_vector_length;
  delete[] circ_n;
  delete[] std;
  delete[] rayleigh_p;
  delete[] bootstrap_p;
  delete[] bootstrap_z;
  if(with_p_opt)
    {  
      delete[] whl;
    }
  delete[] x;

  return 0;
}
