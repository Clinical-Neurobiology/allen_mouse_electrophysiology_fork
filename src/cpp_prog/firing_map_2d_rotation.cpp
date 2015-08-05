/**************************************************************
Copyright (C) 2015 Kevin Allen
firing_map_2d_rotation
Purpose: - calculate r values between 2 maps after rotating one
Author:Kevin Allen
Date:11.09.2008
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
  bool with_x_opt=false;
  bool with_y_opt=false;
  bool with_R_opt=false;
  bool with_W_opt=false;
  bool with_p_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=8;
  int non_opt_arguments; // given by the user
  string cell_file_name; // list of cells
  string interval_file_name; // list of intervals
  int x_bins_opt=0;
  int y_bins_opt=0;
  int res_sampling_rate=20000; // in Hz
  int res_samples_per_whl_sample=512; // relative to res sampling

  int opt; // to get the option
  while ((opt=getopt(argc, argv, "pc:s:w:x:y:W")) != -1)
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
	case 'x':
	  {
	    with_x_opt=true;
	    x_bins_opt=atoi(optarg);
	    break;
	  }
	case 'y':
	  {
	    with_y_opt=true;
	    y_bins_opt=atoi(optarg);
	    break;
	  }

	case 'R':
	  {
	    with_R_opt=true;
	    break;
	  }
	case  'W':
	  {
	    with_W_opt=true;
	    break;
	  }
	case  'p':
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
      cerr << prog_name<< " resfile clufile whlfile int1 int2 smoothing_factor "
	   << "pixels_per_bin_x pixels_per_bin_y  [-c <file_cell_list>] [-i <file_interval_list>] [-x <num_x_bins_in_map>]  [-y <num_y_bins_in_map>]"
	   << "\n \n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu jc24-1404-0405.whl int1 int2 3 8 8" << '\n';
      cerr << '\n';
      cerr <<"option -c, then give the name of a file with list of cells\n";
      cerr <<"option -s, then give the sampling rate of the res file\n";
      cerr <<"option -w, then give the number of res samples per whl sample\n";
      cerr << "option -x, give the maximum number of x bins to use in the map\n";
      cerr << "option -y, give the maximum number of y bins to use in the map\n";
      cerr << "option -W, will not set whl values so that the lowest valid value is 0\n";
      cerr << "option -p, will print the two maps to compare\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n";
      cerr <<"file_interval_list is a list of intervals, two intergers per line with a blank space in between\n"
	   <<"the spikes and occupancy outside the time intervals are removed.";
      cerr << "output: cellno x y firingrate\n\n";
      cerr << "output with -f, a line for each field:cellno mean_x mean_y radius_in_px max_fr num_bins proportion_of_env\n";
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
  string interval1_file_name;
  string interval2_file_name;
  double smoothing_factor;
  double pixels_per_bin_x;
  double pixels_per_bin_y;
  res_file_name = argv[optind];
  clu_file_name = argv[optind+1];
  whl_file_name = argv[optind+2];
  interval1_file_name = argv[optind+3];
  interval2_file_name = argv[optind+4];
  sscanf(argv[optind+5], "%lf", &smoothing_factor);
  sscanf(argv[optind+6], "%lf", &pixels_per_bin_x);
  sscanf(argv[optind+7], "%lf", &pixels_per_bin_y);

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
  if (pixels_per_bin_x < 1)
    { 
      cerr <<prog_name <<": pixels_per_bin_x needs to be a double larger than 0\n";
      return(1);
    }
  if (pixels_per_bin_y < 1)
    { 
      cerr <<prog_name <<": pixels_per_bin_y needs to be an double larger than 0\n";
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
  int* start1_interval; // store the values from the interval file
  int* end1_interval;
  int* start2_interval;
  int* end2_interval;
  int num_cells; // from the clu file
  int first_line_clu;
  // to know how many lines there are in each file
  int res_lines = 0;
  int clu_lines = 0;
  int whl_lines = 0;
  int cell_lines = 0;
  int interval1_lines = 0;
  int interval2_lines = 0;
  
  // pointers to arrays to store the different maps
  double* occ1_map;
  double* one1_place_map;
  double* all1_place_maps;
  double* occ2_map;
  double* one2_place_map;
  double* all2_place_maps;
  double*  rotated_map;


  int target_cell=-1; // clu no
  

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
  first_line_clu=num_cells;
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
  if(with_W_opt==false)// do this unless -W is given as argument
    {// move data in whl file so that the smallest valid value is 0
      normalize_min_to_0(prog_name,x_whl,whl_lines,-1.0);
      normalize_min_to_0(prog_name,y_whl,whl_lines,-1.0);
    }



  /////////////////////////////////////////////////
  //////////////// read the interval files//////////
  /////////////////////////////////////////////////
  if(! file_length(prog_name,interval1_file_name, interval1_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] x_whl;
      delete[] y_whl;
      return 1;
    }
  // get the data in the array res_data
  start1_interval = new  int[interval1_lines];
  end1_interval = new int [interval1_lines];
  if(! read_two_columns_file(prog_name, interval1_file_name, start1_interval, end1_interval, interval1_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] x_whl;
      delete[] y_whl;
      delete[] start1_interval;
      delete[] end1_interval;
      return 1;
    }

  if(! file_length(prog_name,interval2_file_name, interval2_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] x_whl;
      delete[] y_whl;
      delete[] start1_interval;
      delete[] end1_interval;
      return 1;
    }
  // get the data in the array res_data
  start2_interval = new  int[interval2_lines];
  end2_interval = new int [interval2_lines];
  if(! read_two_columns_file(prog_name, interval2_file_name, start2_interval, end2_interval, interval2_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] x_whl;
      delete[] y_whl;
      delete[] start1_interval;
      delete[] end1_interval;
      delete[] start2_interval;
      delete[] end2_interval;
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

  
 ///////////////////////////////////////////////////
 ////// calculate the size of the map //////////////
 ///////////////////////////////////////////////////
  map_size(x_whl,
	   y_whl,
	   whl_lines,
	   pixels_per_bin_x,
	   pixels_per_bin_y,
	   with_x_opt,
	   with_y_opt,
	   x_bins_opt,
	   y_bins_opt,
	   num_bins_x, // to be assigned
	   num_bins_y, // to be assigned
	   total_bins); // to be assigend

  if(total_bins <= 0)
    {
      cerr << prog_name << ": total_bins <= 0\n";
      cerr << prog_name << ": you might want to inspect the whl file\n";
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] x_whl;
      delete[] y_whl;
      delete[] start1_interval;
      delete[] end1_interval;
      delete[] start2_interval;
      delete[] end2_interval;

      return(1);
    }



  /////////////////////////////////////////////////////
  //// assigned the memory to make the firing maps ////
  /////////////////////////////////////////////////////
  x_spike = new double[res_lines];
  y_spike = new double[res_lines];
  occ1_map = new double[total_bins];
  all1_place_maps = new double[total_bins * num_cells];
  occ2_map = new double[total_bins];
  all2_place_maps = new double[total_bins * num_cells];
  rotated_map = new double[total_bins];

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
			   start1_interval,
			   end1_interval,
			   interval1_lines,
			   occ1_map,
			   all1_place_maps,
			   ms_per_sample,
			   res_samples_per_whl_sample,
			   smoothing_factor);
    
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
			   start2_interval,
			   end2_interval,
			   interval2_lines,
			   occ2_map,
			   all2_place_maps,
			   ms_per_sample,
			   res_samples_per_whl_sample,
			   smoothing_factor);

  
  




  for(int i = 0; i < cell_lines; i++)
    {
      target_cell = cells[i];
      one1_place_map=all1_place_maps + (i*total_bins);
      one2_place_map=all2_place_maps + (i*total_bins);
      for(int deg=0; deg < 360; deg=deg+10)
	{
	  for(int j=0; j < total_bins; j++)
	    rotated_map[j]=one2_place_map[j];
	  map_rotate(prog_name,
		     rotated_map,
		     num_bins_x,
		     num_bins_y,
		     deg,
		     -1.0);
	  
	  cout << target_cell << " " << deg << " " << correlation (prog_name,one1_place_map,rotated_map,total_bins,-1.0) << '\n';
	}
    }

  if (with_p_opt)
    {
      for(int i = 0; i < cell_lines; i++)
	{
	  target_cell = cells[i];
	  for(int x = 0; x < num_bins_x; x++)
	    {
	      for(int y = 0; y < num_bins_y; y++)
		{
		  cout << target_cell << '_1' << ' '
		       << x << ' ' 
		       << y << ' '
		       <<  all1_place_maps[((x*num_bins_y) + y)
					   + (total_bins * i)] << '\n'; 
		}
	    }
	  for(int x = 0; x < num_bins_x; x++)
	    {
	      for(int y = 0; y < num_bins_y; y++)
		{
		  cout << target_cell << '_2' << ' '
		       << x << ' ' 
		       << y << ' '
		       <<  all2_place_maps[((x*num_bins_y) + y)
					   + (total_bins * i)] << '\n'; 
		}
	    }
	}
    }


  





  
  delete[] res;
  delete[] clu;
  delete[] x_whl;
  delete[] y_whl;
  delete[] occ1_map;
  delete[] occ2_map;
  delete[] x_spike;
  delete[] y_spike;
  delete[] all1_place_maps;
  delete[] all2_place_maps;
  delete[] cells;
  delete[] start1_interval;
  delete[] end1_interval;
  delete[] start2_interval;
  delete[] end2_interval;
  delete[] rotated_map;
  return 0;
}
