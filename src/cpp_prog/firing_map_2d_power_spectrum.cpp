/**************************************************************
Copyright (C) 2013 Kevin Allen
firing_map_2d_power_spectrum
Purpose: - create the power spectrum fo firing rate map
Author:Kevin Allen
Date:01.07.2013
***************************************************************/

#define DEBUG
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
  bool with_c_opt= false;
  bool with_i_opt=false;
  bool with_S_opt=false;
  bool with_m_opt=false;
  bool with_v_opt=false;
  bool with_p_opt=false;
  char *prog_name = argv[0];
  int num_arg_needed=6;
  int non_opt_arguments; // given by the user
  string cell_file_name; // list of cells
  string interval_file_name; // list of intervals
  int res_sampling_rate=20000; // in Hz
  int res_samples_per_whl_sample=512; // relative to res sampling
  double pixels_per_cm=6;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "i:c:s:w:v:mpS")) != -1)
    {
      switch (opt)
	{
	case  'c':
	  {
	    with_c_opt=true;
	    cell_file_name=optarg;
	    break;
	  }
	case  's':
	  {
	    res_sampling_rate=atoi(optarg);
	    break;
	  }
	case  'w':
	  {
	    res_samples_per_whl_sample=atoi(optarg);
	    break;
	  }
	case 'i':
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
	  }
	case 'v':
	  {
	    with_v_opt=true;
	    pixels_per_cm=atof(optarg);
	    break;
	  }
	case 'S':
	  {
	    with_S_opt=true;
	    break;
	  }
	case 'm':
	  {
	    with_m_opt=true;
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
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr << "Usage for " << prog_name << " is \n";
      cerr << prog_name<< " resfile clufile whlfile smoothing_factor "
	   << "pixels_per_bin_x pixels_per_bin_y  [-c <file_cell_list>] [-i <file_interval_list>]"
	   << "\n \n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu jc24-1404-0405.whl 3 8 8" << '\n';
      cerr << '\n';
      cerr <<"option -c, then give the name of a file with list of cells\n";
      cerr <<"option -i, then give the name of a file with a list of intervals\n";
      cerr <<"option -s, then give the sampling rate of the res file\n";
      cerr <<"option -w, then give the number of res samples per whl sample\n";
      cerr <<"option -v, give pixels per cm, will print the mean running speed in each pixel of the occupancy map\n";
      cerr <<"option -S, shift the spike train over the path of the mouse before doing the analysis\n";
      cerr <<"option -m, will print the firing rate maps\n";
      cerr <<"option -p, print the power spectrum of firing rate maps\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n";
      cerr <<"file_interval_list is a list of intervals, two intergers per line with a blank space in between\n"
	   <<"the spikes and occupancy outside the time intervals are removed.";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
	return (1);
    }
  // variables for file names
  string res_file_name;
  string clu_file_name;
  string whl_file_name;
  double smoothing_factor;
  double pixels_per_bin_x;
  double pixels_per_bin_y;
  res_file_name = argv[optind];
  clu_file_name = argv[optind+1];
  whl_file_name = argv[optind+2];
  sscanf(argv[optind+3], "%lf", &smoothing_factor);
  sscanf(argv[optind+4], "%lf", &pixels_per_bin_x);
  sscanf(argv[optind+5], "%lf", &pixels_per_bin_y);

  if (res_sampling_rate<=0)
    {
      cerr << prog_name << ": res_sampling_rate should be larger than 0\n";
      return(1);
    }
  if (smoothing_factor < 0)
    { 
      cerr <<prog_name <<": smoothing factor needs to be larger or equal to 0\n";
      return(1);
    }
  
  if(res_samples_per_whl_sample<=0)
    {
      cerr << prog_name << ": res_samples_per_whl_sample should be larger than 0\n";
      return(1);
    }
  if(pixels_per_cm<=0)
    {
      cerr << prog_name << ": pixels_per_cm should be larger than 0\n";
      return(1);
    }
  
  
  // pointers to array for the data of the files
  int* res;
  int* clu;
  int* cells; // cell list
  double* x_whl;
  double* y_whl;
  double* x_spike; // position of spikes
  double* y_spike;
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int num_cells; // from the clu file
  // to know how many lines there are in each file
  int res_lines = 0;
  int clu_lines = 0;
  int whl_lines = 0;
  int cell_lines = 0;
  int interval_lines = 0;
  
  // pointers to arrays to store the different maps
  double* occ_map;
  double* one_place_map;
  double* all_place_maps;
  int target_cell=-1; // clu no
  double* ps;
 
  
  int min_shift_ms=20000;
  
  ///////// variables that set the size of the maps ///////////////
  /// variables are assigned a value after reading whl file ///////
  int num_bins_x; // number of bins in x dimension in each map
  int num_bins_y; // 
  int total_bins; // nummber of bins in one map


  double ms_per_sample = (double)res_samples_per_whl_sample/((double)res_sampling_rate/1000); 
  // 512 samples per frame, 20 samples per ms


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
  y_whl = new double[whl_lines];
  if(! read_two_columns_file(prog_name, whl_file_name, x_whl, y_whl, whl_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] x_whl;
      delete[] y_whl;
      return 1;
    }
  normalize_min_to_0(prog_name,x_whl,whl_lines,-1.0);
  normalize_min_to_0(prog_name,y_whl,whl_lines,-1.0);

  ////////////////////////////////////////////////////////////
  //////////////// read the cell list file if needed//////////
  ////////////////////////////////////////////////////////////
  if (with_c_opt==true)
    {
      if(! file_length(prog_name,cell_file_name, cell_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] x_whl;
	  delete[] y_whl;
	  return 1;
	}
      cells = new  int[cell_lines];
      if(! read_one_column_file(prog_name, cell_file_name, cells, cell_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] x_whl;
	  delete[] y_whl;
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
	  delete[] x_whl;
	  delete[] y_whl;
	  return 1;
	}
      // get the data in the array res_data
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] x_whl;
	  delete[] y_whl;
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
	  delete[] x_whl;
	  delete[] y_whl;
	  delete[] start_interval;
	  delete[] end_interval;
	  return 1;
    }

 ///////////////////////////////////////////////////
 ////// calculate the size of the map //////////////
 ///////////////////////////////////////////////////

  map_size_power_2(x_whl,
		   y_whl,
		   whl_lines,
		   pixels_per_bin_x,
		   pixels_per_bin_y,
		   num_bins_x, // to be assigned
		   num_bins_y, // to be assigned
		   total_bins); // to be assigend


  /////////////////////////////////////////////////////
  //// assigned the memory to make the firing maps ////
  /////////////////////////////////////////////////////
  x_spike=new double[res_lines];
  y_spike=new double[res_lines];
  occ_map=new double[total_bins];
  all_place_maps=new double[total_bins * num_cells];
  ps=new double[num_bins_x*(num_bins_y/2+1)];
  

  ///////////////////////////////////////////////////////////////////
  // shift the res values relative to original //
  //////////////////////////////////////////////////////////////////
  if(with_S_opt==true)
    {
      srand((unsigned)time(0));
      shift_spike_train(res, clu,res_lines, res_sampling_rate, min_shift_ms);
    }
  
  //////////////////////////////////////////////////////
  //// make the place firing map of each cell     //////
  //////////////////////////////////////////////////////
  create_place_firing_maps(prog_name,
			   num_bins_x,
			   num_bins_y, 
			   pixels_per_bin_x,
			   pixels_per_bin_y,
			   total_bins,
			   cells,
			   num_cells,
			   x_whl,
			   y_whl,
			   whl_lines,
			   res,
			   clu,
			   res_lines,
			   x_spike,
			   y_spike,
			   start_interval,
			   end_interval,
			   interval_lines,
			   occ_map,
			   all_place_maps,
			   ms_per_sample,
			   res_samples_per_whl_sample,
			   smoothing_factor);
    




  if(with_m_opt)// print the firing rate maps
    for(int i = 0; i < cell_lines; i++)
      {
	target_cell = cells[i];
	one_place_map=all_place_maps+total_bins*i;
	for(int x = 0; x < num_bins_x; x++)
	  {
	    for(int y = 0; y < num_bins_y; y++)
	      {
		cout << target_cell << ' '
		     << x << ' ' 
		     << y << ' '
		     << one_place_map[((x*num_bins_y) + y)] << '\n'; 
	      }
	  }
      }

  if(with_p_opt) // print the power spectrum of the map
    {
      
      for(int i = 0; i < cell_lines; i++)
	{
	  target_cell = cells[i];
	  one_place_map=all_place_maps+total_bins*i;
	  power_spectrum_fftw_2d(prog_name,one_place_map,num_bins_x,num_bins_y,res_sampling_rate,ps);
	}
    }
  delete[] res;
  delete[] clu;
  delete[] x_whl;
  delete[] y_whl;
  delete[] occ_map;
  delete[] x_spike;
  delete[] y_spike;
  delete[] all_place_maps;
  delete[] cells;
  delete[] start_interval;
  delete[] end_interval;
  delete[] ps;
  return 0;
}
