/**************************************************************
Copyright (C) 2012 Kevin Allen
Source file: spike_features_during_stimulation.cpp
Purpose: Print the combination of 1st components on the different wires for spikes outside and inside stimulation intervals.

arguments : clu res fet intervals -c cell_list -i intervals
Author:Kevin Allen
Date:25.06.2012
***************************************************************/
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <math.h>
#include <unistd.h> // gnu c library
#include <cmath>
#include <assert.h>
#include "libelectro.h"
#include "../../config.h"
using namespace std;

/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  // parce the arguments from the command line
  int num_arg_needed=5; // required
  int non_opt_arguments; // given by the user
  char *prog_name=argv[0];
  string interval_file_name;
  string cell_file_name;
  bool with_i_opt=false; // to normalized from 0 to 1
  bool with_c_opt=false; // divide the ouput by a number to get mv scale
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "i:c:")) != -1)
    {
      switch (opt)
	{
	case 'i': // interval list for 
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
	  }
	case 'c': // cell list
	  {
	    with_c_opt=true;
	    cell_file_name=optarg;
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
      cerr << "print principal components of spikes within and without intervals\n";
      cerr << "Usage for " << prog_name << " is \n";
      cerr << prog_name   
	   << " file.res file.clu file.fet file.intervals file.feature_pairs [-i limit_interval_file][-c cell_file]\n";
      cerr <<"Here is an example: "<< prog_name << " ka000.res.1 ka000.clu.1 fka000_01.fet.1 laser.interval.file" << '\n';
      cerr <<"file.intervals are the intervals for which the spikes are compare to other spikes\n";
      cerr <<"file.feature_pairs is a two column files with the comparison of features to do\n";
      cerr <<"Option -i, then give the name of a file containing intervals, analysis will be limited to these intervals\n";
      cerr <<"Option -c, then give a list of cells on which to work\n";
      cerr <<"Output: fet1_fet2 in/out clu_id x y\n";
      cerr << "you gave " << non_opt_arguments << " arg and it needs " << num_arg_needed << "\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }

  // get the required, non-option arguments
  string res_file_name = argv[optind];
  string clu_file_name= argv[optind+1];
  string fet_file_name= argv[optind+2];
  string laser_interval_file_name=argv[optind+3];
  string feature_pair_file_name=argv[optind+4];
  
  int *res;
  int *clu;
  int **fet; // [columns][row]
  int fet_columns;
  int *start_laser_interval;
  int *end_laser_interval;
  int *start_laser_interval_index;
  int *end_laser_interval_index;
  int *cells;
  int *fet_col_1;
  int *fet_col_2;
  int res_lines=0;
  int clu_lines=0;
  int fet_lines=0;
  int feature_pair_lines=0;
  int laser_interval_lines=0;
  int cell_lines=0;
  int num_cells=0;
  bool* spike_is_inside;
  int* start_interval; // for the -i option
  int* end_interval;
  int* start_interval_index;
  int* end_interval_index;
  int interval_lines;
  int num_wires;
  int fetures_per_wire;
  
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

  ////////////////////////////////////////////////////
  //////////////// read the fet file//////////
  ////////////////////////////////////////////////////
  if(! file_length(prog_name, fet_file_name, fet_lines))
    {
      return 1;
    }
  if  (fet_lines != clu_lines)
    {
      cerr << prog_name << ": the size of fet and clu files does not match\n"
	   << fet_lines << " " << clu_lines << '\n';
      delete[] clu ;
      delete[] res;
      return 1;
    }
  if (! read_fisrt_value(prog_name, fet_file_name, fet_columns)) // assign fet_columns
    {
      delete[] clu ;
      delete[] res;
      return 1; 
    }
  fet = new int *[fet_columns]; // allocate pointer for column
  for (int i = 0; i < fet_columns; i++)
    {
      fet[i] = new int[fet_lines-1]; // allocat echo column int for all rows
    }
  if(!read_fet_file(prog_name,fet_file_name,fet,fet_lines))
    {
      for (int i = 0; i < fet_columns; i++)
	{ delete [] fet[i]; }
      delete[] fet;
      delete [] clu ;
      delete [] res;
      return 1; 
    }

  ///////////////////////////////////////////////////////////
  // read the stimulation intervals file ///
  ///////////////////////////////////////////////////////////
  if(! file_length(prog_name,laser_interval_file_name, laser_interval_lines))
    {
      for (int i = 0; i < fet_columns; i++)
	{ delete [] fet[i]; }
      delete[] fet;
      delete[] res;
      delete[] clu;
      return 1;
    }
  // get the data in the array res_data
  start_laser_interval = new  int[laser_interval_lines];
  end_laser_interval = new int [laser_interval_lines];
  if(! read_two_columns_file(prog_name, laser_interval_file_name, start_laser_interval, end_laser_interval, laser_interval_lines))
    {
      for (int i = 0; i < fet_columns; i++)
	{ delete [] fet[i]; }
      delete[] res;
      delete[] clu;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      return 1;
    }
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,laser_interval_lines,start_laser_interval,end_laser_interval))
    {
      for (int i = 0; i < fet_columns; i++)
	{ delete [] fet[i]; }
      delete[] res;
      delete[] clu;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      return 1;
    }
  start_laser_interval_index = new int[laser_interval_lines];
  end_laser_interval_index= new int[laser_interval_lines];
  if(! res_index_for_intervals(prog_name, laser_interval_lines,start_laser_interval, end_laser_interval, res_lines, res, start_laser_interval_index, end_laser_interval_index))
    {
      for (int i = 0; i < fet_columns; i++)
	{ delete [] fet[i]; }
      delete[] res;
      delete[] clu;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_laser_interval_index;
      delete[] end_laser_interval_index;
      return 1;
    }
  

  //////////////////////////////////////////////////////////
  /// read the feature_pairs_file        ///
  ////////////////////////////////////////////////////////// 
  if(! file_length(prog_name,feature_pair_file_name, feature_pair_lines))
    {
      for (int i = 0; i < fet_columns; i++)
	{ delete [] fet[i]; }
      delete[] res;
      delete[] clu;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_laser_interval_index;
      delete[] end_laser_interval_index;
      return 1;
    }
  // get the data in the array res_data
  fet_col_1 = new  int[feature_pair_lines];
  fet_col_2 = new int [feature_pair_lines];
  if(! read_two_columns_file(prog_name, feature_pair_file_name, fet_col_1,fet_col_2, feature_pair_lines))
    {
      for (int i = 0; i < fet_columns; i++)
	{ delete [] fet[i]; }
      delete[] res;
      delete[] clu;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_laser_interval_index;
      delete[] end_laser_interval_index;
      delete[] fet_col_1;
      delete[] fet_col_2;
      return 1;
    }

  // check that the numbers are from 0 to fet_columns
  for (int i = 0; i < feature_pair_lines; i++)
    {
      if (fet_col_1[i]<0|| fet_col_1[i]>fet_columns-1|| fet_col_2[i]<0||fet_col_2[i] > fet_columns-1)
	{
	  cerr <<prog_name <<": a feature (" << fet_col_1[i] << " or " << fet_col_2[i] << ")from the feature pair file is out of range\n";
	  for (int i = 0; i < fet_columns; i++)
	    { delete [] fet[i]; }
	  delete[] res;
	  delete[] clu;
	  delete[] start_laser_interval;
	  delete[] end_laser_interval;
	  delete[] start_laser_interval_index;
	  delete[] end_laser_interval_index;
	  delete[] fet_col_1;
	  delete[] fet_col_2;
	}
    }








  /////////////////////////////////////////////////
  //////////////// read the interval file//////////
  /////////////////////////////////////////////////
  if(with_i_opt==true)
    {
      if(! file_length(prog_name,interval_file_name, interval_lines))
  	{
	  for (int i = 0; i < fet_columns; i++)
	    { delete [] fet[i]; }
	  delete[] fet;
	  delete[] res;
	  delete[] clu;
	  delete[] start_laser_interval;
	  delete[] end_laser_interval;
	  delete[] start_laser_interval_index;
	  delete[] end_laser_interval_index;
	  delete[] fet_col_1;
	  delete[] fet_col_2;
	  return 1;
  	}
      // get the data in the array res_data
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
  	{
	  for (int i = 0; i < fet_columns; i++)
	    { delete [] fet[i]; }
	  delete[] fet;
	  delete[] res;
	  delete[] clu;
	  delete[] start_laser_interval;
	  delete[] end_laser_interval;
	  delete[] start_laser_interval_index;
	  delete[] end_laser_interval_index;
	  delete[] start_interval;
  	  delete[] end_interval;
	  delete[] fet_col_1;
	  delete[] fet_col_2;
  	  return 1;
  	}
    }
  else // if the option interval was not given, make an interval covering all session
    {
      interval_lines=1;
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      start_interval[0]= 0;
      end_interval[0] =res[res_lines-1]+1; // get the largest res value and add 1 to analys all spikes
    }
  
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,interval_lines,start_interval,end_interval))
    {
      for (int i = 0; i < fet_columns; i++)
	{ delete [] fet[i]; }
      delete[] fet;
      delete[] res;
      delete[] clu;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_laser_interval_index;
      delete[] end_laser_interval_index;
      delete[] start_interval;
      delete[] end_interval;
      delete[] fet_col_1;
      delete[] fet_col_2;
      return 1;
    }
  
  // get the res index for each interval
  start_interval_index = new int [interval_lines];
  end_interval_index = new int [interval_lines];
  if(! res_index_for_intervals(prog_name, interval_lines,start_interval, end_interval, res_lines, res, start_interval_index, end_interval_index))
    {
      for (int i = 0; i < fet_columns; i++)
	{ delete [] fet[i]; }
      delete[] fet;
      delete[] res;
      delete[] clu;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_laser_interval_index;
      delete[] end_laser_interval_index;
      delete[] fet_col_1;
      delete[] fet_col_2;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      return 1;
    }
 


 
  // set the values in the clu file that are outside intervals to -1, so will not be considered
  // this way, no need to care about the -i option intervals below
  set_res_outside_interval_to_minus_one(interval_lines,
					start_interval_index,
					end_interval_index,
					res_lines,
					clu);
    
  if (with_c_opt==true)
    {
      if(! file_length(prog_name,cell_file_name, cell_lines))
	{
	  for (int i = 0; i < fet_columns; i++)
	    { delete [] fet[i]; }
	  delete[] fet;
	  delete[] res;
	  delete[] clu;
	  delete[] start_laser_interval;
	  delete[] end_laser_interval;
	  delete[] start_laser_interval_index;
	  delete[] end_laser_interval_index;
	  delete[] fet_col_1;
	  delete[] fet_col_2;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] start_interval_index;
	  delete[] end_interval_index;
	  return 1;
	}
      cells = new  int[cell_lines];
      if(! read_one_column_file(prog_name, cell_file_name, cells, cell_lines))
	{
	  for (int i = 0; i < fet_columns; i++)
	    { delete [] fet[i]; }
	  delete[] fet;
	  delete[] res;
	  delete[] clu;
	  delete[] start_laser_interval;
	  delete[] end_laser_interval;
	  delete[] start_laser_interval_index;
	  delete[] end_laser_interval_index;
	  delete[] fet_col_1;
	  delete[] fet_col_2;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] start_interval_index;
	  delete[] end_interval_index;
	  delete[] cells;
	  return 1;
	}
      num_cells=cell_lines;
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

  // set the spikes as within or outside the laser intervals
  spike_is_inside=new bool [res_lines];
  are_spikes_within_intervals(res,res_lines,start_laser_interval_index, end_laser_interval_index,laser_interval_lines,spike_is_inside);

  for (int i = 0; i < feature_pair_lines; i++)
    {
      for(int j = 0; j < cell_lines; j++)
	{
	  for (int k =0; k < res_lines; k++)
	    {
	      if (cells[j]==clu[k])
		{
		  if (spike_is_inside[k]==true)
		    {
		      cout << fet_col_1[i] << "_" << fet_col_2[i] << " in " << cells[j] << " " 
			   << fet[fet_col_1[i]][k] << " " << fet[fet_col_2[i]][k] << '\n';
		    }
		  else
		    {
		      cout << fet_col_1[i] << "_" << fet_col_2[i] << " out " << cells[j] << " " 
			   << fet[fet_col_1[i]][k] << " " << fet[fet_col_2[i]][k] << '\n';
		    }
		}
	    }
	}
    }

for (int i = 0; i < fet_columns; i++)
  { delete [] fet[i]; }
delete[] res;
delete[] clu;
delete[] start_interval;
delete[] end_interval;
delete[] start_laser_interval;
delete[] end_laser_interval;
delete[] fet_col_1;
delete[] fet_col_2;
delete[] start_interval_index;
delete[] end_interval_index;
delete[] cells;
delete[] spike_is_inside;
return 0;
}


