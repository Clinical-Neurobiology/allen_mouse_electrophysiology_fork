/**************************************************************
Copyright (C) 2013 Kevin Allen
spike_triggered_spatial_autocorrelation
Purpose: - create the spatial autocorrelation taking only into account spikes
                 with a maximum inter-spike interval
         - print firing_maps
         - print spatial_autocorrelation
         - print grid score
Compile:g++ -Wall -g -o spike_triggered_spatial_autocorrelation spike_triggered_spatial_autocorrelation.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:08.05.2013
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
  bool with_g_opt=false;
  bool with_m_opt=false;
  bool with_a_opt=false;
  bool with_p_opt=false;
  bool with_z_opt=false;
  bool with_S_opt=false;
  bool with_W_opt=false;
  bool with_C_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=8;
  int non_opt_arguments; // given by the user
  string cell_file_name; // list of cells
  string interval_file_name; // list of intervals
  int res_sampling_rate=20000; // in Hz
  int res_samples_per_whl_sample=512; // relative to res sampling
  double field_threshold=0.2;
  int num_shufflings=100;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "c:i:ag:ms:pzS:Ww:C")) != -1)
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
	case 'g':
	  {
	    with_g_opt=true;
	    field_threshold=atof(optarg);
	    break;
	  }
	case 'a':
	  {
	    with_a_opt=true;
	    break;
	  }
	case 'p':
	  {
	    with_p_opt=true;
	    break;
	  }
	case 'z':
	  {
	    with_z_opt=true;
	    break;
	  }
	case 'm':
	  {
	    with_m_opt=true;
	    break;
	  }
	case 's':
	  {
	    res_sampling_rate=atoi(optarg);
	    break;
	  }
	case 'S':
	  {
	    with_S_opt=true;
	    num_shufflings=atoi(optarg);
	    break;
	  }
	case 'C':
	  {
	    with_C_opt=true;
	    break;
	  }
	case 'W':
	  {
	    with_W_opt=true;
	    break;
	  }
	case  'w':
	  {
	    res_samples_per_whl_sample=atoi(optarg);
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
	   << "pixels_per_bin_x pixels_per_bin_y min_isi_ms max_isi_ms [-c <file_cell_list>] [-i <file_interval_list>]"
	   << "\n \n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu jc24-1404-0405.whl 3 8 8 2000 4000" << '\n';
      cerr << '\n';
      cerr <<"option -c, then give the name of a file with list of cells\n";
      cerr <<"option -i, then give the name of a file with a list of intervals\n";
      cerr <<"option -g, will print the grid score of the spatial autocorrelation, give the field threshold\n";
      cerr <<"option -a, will print the spatial autocorrelation\n";
      cerr <<"option -m, will print sparsity peak_rate\n";
      cerr <<"option -s, give the sampling rate\n";
      cerr <<"option -p, print the relative paths used in the analysis\n";
      cerr <<"option -z, print the relative spike position used in the analysis\n"; 
      cerr <<"option -S, do shufflings, use with -g or -m but not -a, -p or -z\n";
      cerr << "option -W, will set whl values so that the lowest valid value is 0\n";
      cerr << "option -w, then give the number of res samples per whl sample\n";
      cerr << "option -C, will output a map obtained after shifting the spikes on the path of the animal\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n";
      cerr <<"file_interval_list is a list of intervals, two intergers per line with a blank space in between\n";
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
  int pixels_per_bin_x;
  int pixels_per_bin_y;
  double min_isi_ms;
  double max_isi_ms;
  double* spa_score;
  double* peak_firing_rate;
  
  res_file_name = argv[optind];
  clu_file_name = argv[optind+1];
  whl_file_name = argv[optind+2];
  sscanf(argv[optind+3], "%lf", &smoothing_factor);
  sscanf(argv[optind+4], "%d", &pixels_per_bin_x);
  sscanf(argv[optind+5], "%d", &pixels_per_bin_y);
  sscanf(argv[optind+6], "%lf", &min_isi_ms);
  sscanf(argv[optind+7], "%lf", &max_isi_ms);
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
      cerr <<prog_name <<": pixels_per_bin_x needs to be an integer larger than 0\n";
      return(1);
    }
  if (pixels_per_bin_y < 1)
    { 
      cerr <<prog_name <<": pixels_per_bin_y needs to be an integer larger than 0\n";
      return(1);
    }

  if(min_isi_ms<0)
    {
      cerr <<prog_name <<": min_isi_ms should be at least 0 ms\n";
      cerr << "min_isi_ms:" << min_isi_ms << '\n';
      return(1);
    }
  if(max_isi_ms<=min_isi_ms)
    {
      cerr <<prog_name <<": max_isi_ms should be larger than min_isi_ms\n";
      cerr << "max_isi_ms:" << max_isi_ms << '\n';
      cerr << "min_isi_ms:" << min_isi_ms << '\n';
      return(1);
    }

  if(with_g_opt==true&&with_m_opt==true)
    {
      cerr << prog_name << ": -g can't be used with -m\n";
      return(1);
    }
  if(with_S_opt==true)
    {
      if(with_g_opt==false&&with_m_opt==false)
	{
	  cerr <<prog_name << ": -S should be used with -g or -m\n";
	  return(1);
	}
      if(with_a_opt==true)
	{
	  cerr << prog_name << ": -S can't be used with -a\n";
	  return(1);
	}
      if(with_p_opt==true)
	{
	  cerr << prog_name << ": -S can't be used with -p\n";
	  return(1);
	}
      if(with_z_opt==true)
	{
	  cerr << prog_name << ": -S can't be used with -z\n";
	  return(1);
	}
    }
  if(with_C_opt==true)
    if(with_g_opt==true||with_m_opt==true||with_a_opt==true||with_p_opt==true||with_z_opt==true)
      {
	  cerr << prog_name << ": -c can't be used with -g, -m, -a, -p or -z\n";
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

  // for shufflings
  int min_shift_ms=20000; // for shifting spikes on path
  int* res_cp;
  int* clu_cp;

  
  // pointers to arrays to store the different maps
  double* all_occ_maps;
  double* one_occ_map;
  double* one_place_map;
  double* all_place_maps;
  double* all_auto_maps=NULL;
  double* one_auto_map;
  double* shrinked_map=NULL;
  int sx,sy; // size shrinked map
  int target_cell; // clu no
  
  ///////// variables that set the size of the maps ///////////////
  /// variables are assigned a value after reading whl file ///////
  int num_bins_x; // number of bins in x dimension in each map
  int num_bins_y; // 
  int total_bins; // nummber of bins in one map
  int auto_num_bins_x; // number of bins in x dimension in each map
  int auto_num_bins_y; // 
  int auto_total_bins; // nummber of bins in one map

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
  if(with_W_opt)
    {// move data in whl file so that the smallest valid value is 0
      normalize_min_to_0(prog_name,x_whl,whl_lines,-1.0);
      normalize_min_to_0(prog_name,y_whl,whl_lines,-1.0);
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
  
  
  ////////////////////////////////////////////////////////////////////////////////////////////////
  ////// calculate the size of the spatial autocorrelation ////////////
  ///////////////////////////////////////////////////////////////////////////////////////////////

  map_size_autocorrelation(x_whl,y_whl,whl_lines,
			   pixels_per_bin_x, pixels_per_bin_y,
			   num_bins_x, // to be assigned
			   num_bins_y, // to be assigned
			   total_bins); // to be assigend
  // will have twice the x and y size than normal 2d maps
  // the idea is that 0,0 is in the middel of the array
  //  at num_bins_x/2, num_bins_y/2

  
  x_spike = new double[res_lines];
  y_spike = new double[res_lines];
  all_occ_maps = new double[total_bins * num_cells]; // one occ per cell
  all_place_maps = new double[total_bins * num_cells]; // one maps per cell
  shrinked_map= new double[total_bins];


  // by default calculate the firing maps
  create_place_firing_maps_spike_triggered(prog_name,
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
					   all_occ_maps, // array to be filled
					   all_place_maps, // array to be filled
					   ms_per_sample,
					   res_samples_per_whl_sample,
					   smoothing_factor,
					   min_isi_ms,
					   max_isi_ms,
					   res_sampling_rate);
    
  if(with_g_opt==false&&with_m_opt==false&&with_a_opt==false&&with_p_opt==false&&with_z_opt==false)
    {
      // print the firing rate map
      if(with_C_opt==true) // shift spike trains on the path
	{
	  srand((unsigned)time(0));
	  res_cp = new int[res_lines];
	  clu_cp = new int[res_lines];
	  // make a backup of the res and clu arrays
	  for (int i = 0; i < res_lines; i++)
	    {
	      res_cp[i]=res[i];
	      clu_cp[i]=clu[i];
	    }

	 
	  // this will change res and clu arrays
	  shift_spike_train(res, clu,res_lines, res_sampling_rate, min_shift_ms);
	  // recalculate the spike-triggered firing map
	  create_place_firing_maps_spike_triggered(prog_name,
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
						   all_occ_maps, // array to be filled
						   all_place_maps, // array to be filled
						   ms_per_sample,
						   res_samples_per_whl_sample,
						   smoothing_factor,
						   min_isi_ms,
						   max_isi_ms,
						   res_sampling_rate);
	  
	  // set the res and clu to what they were before
	  for (int i = 0; i < res_lines; i++)
	    {
	      res[i]=res_cp[i];
	      clu[i]=clu_cp[i];
	    }
	  delete[] res_cp;
	  delete[] clu_cp;
	}
      for(int i = 0; i < cell_lines; i++)
	{
	  target_cell = cells[i];
	  one_place_map = all_place_maps + (i*total_bins);
	  for(int x = 0; x < num_bins_x; x++)
	    {
	      for(int y = 0; y < num_bins_y; y++)
		{
		  cout << target_cell << ' '
		       << x << ' ' 
		       << y << ' '
		       <<  one_place_map[((x*num_bins_y) + y)] << '\n'; 
		}
	    }
	}
    }
     

  if(with_g_opt==true || with_a_opt==true)
    { // allocate memory for autocorrelation
      auto_num_bins_x = (num_bins_x*2)+1; 
      auto_num_bins_y = (num_bins_y*2)+1;
      auto_total_bins = auto_num_bins_x * auto_num_bins_y;
      all_auto_maps = new double[auto_total_bins * cell_lines];
    }
  if(with_a_opt==true)
    { // print spatial autocorrelation
      for(int i = 0; i < cell_lines; i++)
	{       
	  // use a pointer to place give the address for each cell
	  one_auto_map = all_auto_maps + (i*auto_total_bins);
	  // use a pointer to place give the address for each cell
	  one_place_map = all_place_maps + (i*total_bins);
	  // make the spatial autocorrelation map
	  create_spatial_autocorrelation_map(prog_name,
					     one_place_map, 
					     one_auto_map,
					     num_bins_x,
					     num_bins_y,
					     auto_num_bins_x,
					     auto_num_bins_y,
					     20); // min of bins to get a r value
	  
	  // use a pointer to place give the address for each cell
	  target_cell = cells[i];
      	  for(int x = 0; x < auto_num_bins_x; x++)
	    {
	      for(int y = 0; y < auto_num_bins_y; y++)
		{
		  cout << target_cell << ' '
		       << x << ' ' 
		       << y << ' ' 
		       <<  one_auto_map[((x*auto_num_bins_y) + y)] << '\n'; 
		}
	    }
	}
    }
  if(with_g_opt)
    { // print grid score
      if(with_S_opt==false)
	{ // no shuffling
	  for(int i = 0; i < cell_lines; i++)
	    {       
	      // use a pointer to place give the address for each cell
	      one_auto_map = all_auto_maps + (i*auto_total_bins);
	      // use a pointer to place give the address for each cell
	      one_place_map = all_place_maps + (i*total_bins);
	      // move map within the array so it it as small as possible
	      shrink_map(one_place_map,num_bins_x,num_bins_y,shrinked_map,sx, sy, -1);
	      // make the spatial autocorrelation map
	      create_spatial_autocorrelation_map(prog_name,
						 shrinked_map, 
						 one_auto_map,
						 sx,
						 sy,
						 (sx*2)+1,
						 (sy*2)+1,
						 20); // min of bins to get a r value
	      // use a pointer to place give the address for each cell
	      cout << cells[i] << " " << gridness_score(prog_name,
							one_auto_map,
							(sx*2)+1,
							(sy*2)+1,
							pixels_per_bin_x,
							40, //number_fields_to_detect,
							10, //min_num_bins_per_field,
							field_threshold, 
							2, //rotation_degrees, not used
							-2.) << '\n';
	    }
	}
      if(with_S_opt==true)
	{ // do shufflings
	  srand((unsigned)time(0));
	  res_cp = new int[res_lines];
	  clu_cp = new int[res_lines];
	  // make a backup of the res and clu arrays
	  for (int i = 0; i < res_lines; i++)
	    {
	      res_cp[i]=res[i];
	      clu_cp[i]=clu[i];
	    }
	  for(int shuf = 0; shuf < num_shufflings;shuf++)
	    {
	      // start with the original clu and res arrays
	      for (int i = 0; i < res_lines; i++)
		{
		  res[i]=res_cp[i];
		  clu[i]=clu_cp[i];
		}
	      // this will change res and clu arrays
	      shift_spike_train(res, clu,res_lines, res_sampling_rate, min_shift_ms);
	      // recalculate the spike-triggered firing map
	      create_place_firing_maps_spike_triggered(prog_name,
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
						       all_occ_maps, // array to be filled
						       all_place_maps, // array to be filled
						       ms_per_sample,
						       res_samples_per_whl_sample,
						       smoothing_factor,
						       min_isi_ms,
						       max_isi_ms,
						       res_sampling_rate);
						       
	      // recreate the spatial autocorrelation map, and print grid score for each cell
	      for(int i = 0; i < cell_lines; i++)
		{       
		  // use a pointer to place give the address for each cell
		  one_auto_map = all_auto_maps + (i*auto_total_bins);
		  // use a pointer to place give the address for each cell
		  one_place_map = all_place_maps + (i*total_bins);
		  // move map within the array so it it as small as possible
		  shrink_map(one_place_map,num_bins_x,num_bins_y,shrinked_map,sx, sy, -1);
		  // make the spatial autocorrelation map
		  create_spatial_autocorrelation_map(prog_name,
						     shrinked_map, 
						     one_auto_map,
						     sx,
						     sy,
						     (sx*2)+1,
						     (sy*2)+1,
						     20); // min of bins to get a r value
		  // use a pointer to place give the address for each cell
		  cout << cells[i] << " " << gridness_score(prog_name,
							    one_auto_map,
							    (sx*2)+1,
							    (sy*2)+1,
							    pixels_per_bin_x,
							    40, //number_fields_to_detect,
							    10, //min_num_bins_per_field,
							    field_threshold, 
							    2, //rotation_degrees, not used
							    -2.) << '\n';
		}
	    }
	  delete[] res_cp;
	  delete[] clu_cp;
	}
    }
  
  if (with_m_opt) 
    {// print clu sparsity fr_at_peak for each map
      // info score not used because it would need a spike_triggered position values
      spa_score = new double [cell_lines];
      peak_firing_rate = new double [cell_lines];
      for(int i = 0; i < cell_lines ; i++)
	{
	  target_cell = cells[i];
	  // use a pointer to place give the address for each cell
	  one_place_map=all_place_maps + (i*total_bins);
	  one_occ_map=all_occ_maps+(i*total_bins);
	  spa_score[i]=sparsity_score (prog_name,
				       one_place_map,
				       one_occ_map,
				       total_bins);
	  peak_firing_rate[i]=find_max(total_bins, one_place_map);
	}
      for(int i = 0; i < cell_lines ; i++)
	{
	  target_cell = cells[i];
	  cout << target_cell << " "  << spa_score[i] << " " << peak_firing_rate[i] << '\n';
	}
      delete[] spa_score;
      delete[] peak_firing_rate;
    }
  if (with_p_opt)
    {// print the relative paths used in the analysis for each cell
      //      print_spike_triggered_path_per_cell(prog_name,cells,num_cells,x_whl,y_whl, whl_lines,res, clu, res_lines, x_spike, y_spike, start_interval, end_interval, interval_lines, ms_per_sample, res_samples_per_whl_sample, time_ms_around_spike,res_sampling_rate);
    }
  if(with_z_opt)
    {// print the relative spike position used in the analysis for each cell
      //print_spike_triggered_spikes_per_cell(prog_name,cells,num_cells,x_whl,y_whl, whl_lines,res, clu, res_lines, x_spike, y_spike, start_interval, end_interval, interval_lines, ms_per_sample, res_samples_per_whl_sample, time_ms_around_spike,res_sampling_rate);
    }
  if(with_a_opt|| with_g_opt)
    {
      delete[] all_auto_maps;
    }
  delete[] res;
  delete[] clu;
  delete[] x_whl;
  delete[] y_whl;
  delete[] all_occ_maps;
  delete[] x_spike;
  delete[] y_spike;
  delete[] all_place_maps;
  delete[] cells;
  delete[] start_interval;
  delete[] end_interval;
  delete[] shrinked_map;
  return 0;
}
