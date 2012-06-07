/**************************************************************
Copyright (C) 2010 Kevin Allen
firing_map_2d
Purpose: - create the firing rate map of cells 
         - print information concerning the fields in the firing maps
         - (to be written) print the crosscorrelation between firing rate maps
Compile:g++ -Wall -g -o firing_map_2d firing_map_2d.cpp ../../lib/libelectro.a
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
int identify_border_pixels_in_occupancy_map(double* occ_map, int num_bins_x, int num_bins_y, int* border_map, int* border_x, int* border_y, int& num_bins_border);
int find_border_starting_point(double* occ_map, int num_bins_x, int num_bins_y,int*border_map,int*border_x,int* border_y,int& num_bins_border);
int find_an_adjacent_border_pixel(double* occ_map, int num_bins_x, int num_bins_y,int*border_map,int*border_x,int* border_y,int& num_bins_border);
/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  bool with_c_opt= false;
  bool with_i_opt=false;
  bool with_x_opt=false;
  bool with_y_opt=false;
  bool with_t_opt=false;
  bool with_f_opt=false;
  bool with_d_opt=false;
  bool with_m_opt=false;
  bool with_r_opt=false;
  bool with_o_opt=false;
  bool with_z_opt=false;
  bool with_a_opt=false;
  bool with_e_opt=false;
  bool with_l_opt=false;
  bool with_u_opt=false;
  bool with_j_opt=false;
  bool with_k_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=6;
  int non_opt_arguments; // given by the user
  string cell_file_name; // list of cells
  string interval_file_name; // list of intervals
  int x_bins_opt;
  int y_bins_opt;
  int percent_threshold_field =20; // percent of the peak firing rate
  double min_peak_field=5; // in Hz
  int min_bins_in_field=10; 
  int res_sampling_rate=20000; // in Hz
  int res_samples_per_whl_sample=512; // relative to res sampling
  int correlation_type=0;// correlation for map similarity 0 : all data but -1, 1 removes bins when both cells are at -1
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "s:w:c:i:x:y:t:p:fb:dmr:ozaelujk")) != -1)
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
	case 't':
	  {
	    with_t_opt=true;
	    percent_threshold_field = atoi(optarg);
	    break;
	  }
	case 'f':
	  {
	    with_f_opt=true;
	    break;
	  }
	case 'p':
	  {
	    min_peak_field= atoi(optarg);
	    break;
	  }
	case 'b':
	  {
	    min_bins_in_field=atoi(optarg);
	    break;
	  }
	case 'd':
	  {
	    with_d_opt=true;
	    break;
	  }
	case 'm':
	  {
	    with_m_opt=true;
	    break;
	  }
	case 'r':
	  {
	    with_r_opt=true;
	    correlation_type=atoi(optarg);
	    break;
	  }
	case 'a':
	  {
	    with_a_opt=true;
	    break;
	  }
	case 'o':
	  {
	    with_o_opt=true;
	    break;
	  }
	case 'z':
	  {
	    with_z_opt=true;
	    break;
	  }
	case 'e':
	  {
	    with_e_opt=true;
	    break;
	  }
	case 'l':
	  {
	    with_l_opt=true;
	    break;
	  }
	case 'u':
	  {
	    with_u_opt=true;
	    break;
	  }
	case 'j':
	  {
	    with_j_opt=true;
	    break;
	  }
	case 'k':
	  {
	    with_k_opt=true;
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
	   << "pixels_per_bin_x pixels_per_bin_y  [-c <file_cell_list>] [-i <file_interval_list>] [-x <num_x_bins_in_map>]  [-y <num_y_bins_in_map>]"
	   << "\n \n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu jc24-1404-0405.whl 3 8 8" << '\n';
      cerr << '\n';
      cerr <<"option -c, then give the name of a file with list of cells\n";
      cerr <<"option -i, then give the name of a file with a list of intervals\n";
      cerr <<"option -f, will output the information regarding the fields: x y radius max_fr num_bins_field proportion_env\n";
      cerr <<"option -p, to define the min peak friring for a field, default 5Hz\n";
      cerr <<"option -t, to define the threshold of a field as a percentage of the peak, set to " << percent_threshold_field << "\n";
      cerr <<"option -b, to define min_number_bins_in_field, set to " << min_bins_in_field << " \n";
      cerr <<"option -d, print the map after field detection\n";
      cerr <<"option -m, print the info_score sparsity fr_at_peak standard_deviation for each map\n";
      cerr <<"option -r, print the correlation between all possible pairs of maps, arg 0: all bins not at -1, arg 1: all bins not -1 or not both at < 0.01 \n";
      cerr <<"option -a, print the crosscorrelation between all possible pairs of maps\n";
      cerr <<"option -s, then give the sampling rate of the res file\n";
      cerr <<"option -w, then give the number of res samples per whl sample\n";
      cerr <<"option -o, print the percentage of field overlap between all possible pairs of maps\n";
      cerr <<"option -z, print the time in the overlapping field between all possible pairs of maps\n";
      cerr <<"option -e, print a map with the peak firing rate pixel in the middle of the map, twice the size of normal map\n";
      cerr <<"option -l, print the mean distance between peak firing rate location and the spikes\n";
      cerr <<"option -u, print the occupency map\n";
      cerr <<"option -j, print detected borders\n";
      cerr <<"option -k, print border score as in Solstad 2008 in Science\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n";
      cerr <<"file_interval_list is a list of intervals, two intergers per line with a blank space in between\n"
	   <<"the spikes and occupency outside the time intervals are removed.";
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
  double smoothing_factor;
  int pixels_per_bin_x;
  int pixels_per_bin_y;
  res_file_name = argv[optind];
  clu_file_name = argv[optind+1];
  whl_file_name = argv[optind+2];
  sscanf(argv[optind+3], "%lf", &smoothing_factor);
  sscanf(argv[optind+4], "%d", &pixels_per_bin_x);
  sscanf(argv[optind+5], "%d", &pixels_per_bin_y);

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
  if ( correlation_type!=0 && correlation_type!=1)
    {
      cerr <<prog_name <<": correlation_type given with option -r should be 0 or 1\n";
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
  int target_cell; // clu no
  
  int* border_map;
  int* border_x;
  int* border_y;
  int num_bins_border;
  ///////// variables that set the size of the maps ///////////////
  /// variables are assigned a value after reading whl file ///////
  int num_bins_x; // number of bins in x dimension in each map
  int num_bins_y; // 
  int total_bins; // nummber of bins in one map


  double ms_per_sample = (double)res_samples_per_whl_sample/((double)res_sampling_rate/1000); 
  // 512 samples per frame, 20 samples per ms


  // variables for field detection
  double max_fr;
  double threshold_hz;
  double mean_x_field;
  double mean_y_field;
  double radius_field;
  //  double peak_field;
  int num_bins_field;

  // variables for the correlation between peaks
  int num_pairs;
  int* p1;
  int* p2;
  double* map_p1;
  double* map_p2;
  double r;
  double overlap;
   double* spatial_crosscorrelation;
  int size_crosscorrelation_x;
  int size_crosscorrelation_y;
  int size_crosscorrelation_total;
  double* valid_values_p1; // for map correlation
  double* valid_values_p2;

  // variables for the map centered on the peak
  double* centered_map;
  double* one_centered_map;
  int num_bins_x_centered_map;
  int num_bins_y_centered_map;
  int peak_x;
  int peak_y;
  double peak_fr;

  // variables to calculate the mean distance of spikes from peak firing rate
  double* distance;
  int num_spikes;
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


  /////////////////////////////////////////////////////
  //// assigned the memory to make the firing maps ////
  /////////////////////////////////////////////////////
  x_spike = new double[res_lines];
  y_spike = new double[res_lines];
  occ_map = new double[total_bins];
  all_place_maps = new double[total_bins * num_cells];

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
    



  //////////////////////////////////////////////////////////////////////////////
  ///      the rest depends on the options given by user               /////////
  //////////////////////////////////////////////////////////////////////////////
  if (with_f_opt==false && with_d_opt == false && with_m_opt == false && with_r_opt == false&& with_o_opt==false && with_t_opt==false && with_z_opt == false&&with_a_opt==false&&with_e_opt==false&&with_l_opt==false&&with_u_opt==false&&with_j_opt==false&&with_k_opt) // print the place maps
    {
      
      for(int i = 0; i < cell_lines; i++)
	{
	  target_cell = cells[i];
	  for(int x = 0; x < num_bins_x; x++)
	    {
	      for(int y = 0; y < num_bins_y; y++)
		{
		  cout << target_cell << ' '
		       << x << ' ' 
		       << y << ' '
		       <<  all_place_maps[((x*num_bins_y) + y)
					    + (total_bins * i)] << '\n'; 
		}
	    }
	}
    }

  if (with_u_opt==true) // print the occupency map
    {
      for(int x = 0; x < num_bins_x; x++)
	{
	  for(int y = 0; y < num_bins_y; y++)
	    {
	      cout << x << ' ' 
		   << y << ' '
		   <<  occ_map[((x*num_bins_y)+y)] << '\n'; 
	    }
	}
    }

  if (with_m_opt==true) // print clu info_score sparsity fr_at_peak for each map
    {
      // get the total occupency time
      double occupency_total_time=0;
      for (int i = 0; i < total_bins; i++)
	{
	  if (occ_map[i]!=-1.0)
	    {
	      occupency_total_time=occupency_total_time+occ_map[i];
	    } 
	}
      

      for(int i = 0; i < cell_lines ; i++)
	{     


	  target_cell = cells[i];
	  // use a pointer to place give the address for each cell
	  one_place_map=all_place_maps + (i*total_bins);
	  cout << target_cell 
	       << " " 
	       << information_score (prog_name,
				     target_cell,
				     res, 
				     clu,
				     x_spike,
				     res_lines,
				     one_place_map,
				     occ_map,
				     total_bins) << " "
	       << sparsity_score (prog_name,
				  target_cell,
				  res,
				  clu,
				  x_spike,
				  res_lines,
				  one_place_map,
				  occ_map,
				  total_bins) << " "
	       << find_max(total_bins, one_place_map) << " " 
	       << standard_deviation(total_bins,one_place_map,-1.0) 	    
	       << "\n";
	}
    }
  if (with_f_opt==true) // do the field detection for the map and then output the data relative to fields
    {
      int valid_bins = 0;
      // get number of bins not at -1 in occupency map
      for (int i = 0; i < total_bins; i++)
	{
	  if (occ_map[i]!=-1.0)
	    {
	      valid_bins++;
	    }
	}
      for(int i = 0; i < cell_lines; i++)
	{
	  target_cell = cells[i];
	  // use a pointer to place give the address for each cell
	  one_place_map = all_place_maps + (i*total_bins);
	  max_fr=find_max(total_bins,one_place_map);
	  while(max_fr>=min_peak_field)
	    {
	      threshold_hz = max_fr*percent_threshold_field/100;
	      detect_one_field(one_place_map,
			       num_bins_x,
			       num_bins_y,
			       min_bins_in_field,
			       threshold_hz,
			       mean_x_field,
			       mean_y_field,
			       radius_field,
			       num_bins_field,
			       -1.0);
	      if (mean_x_field != -1)
		{
		  cout << target_cell 
		       << " " 
		       << mean_x_field*pixels_per_bin_x+pixels_per_bin_x/2 << " " // x 
		       << mean_y_field*pixels_per_bin_x+pixels_per_bin_x/2 << " " // y
		       << radius_field*pixels_per_bin_x << " " // radius
		       << max_fr << " " 
		       << num_bins_field << " " // field size
		       << num_bins_field/(double)valid_bins << " "  // proportion of env cover by field
		       << valid_bins << "\n";
		}
	      
		max_fr=find_max(total_bins,one_place_map);
	    
	    }
	}
    }
  if (with_d_opt==true) // do the field detection and then print the map
    {
      for(int i = 0; i < cell_lines; i++)
	{
	  target_cell = cells[i];
	  // use a pointer to place give the address for each cell
	  one_place_map = all_place_maps + (i*total_bins);
	  max_fr=find_max(total_bins,one_place_map);
	  while(max_fr>=min_peak_field)
	    {
	      threshold_hz = max_fr*percent_threshold_field/100;
	      detect_one_field(one_place_map,
			       num_bins_x,
			       num_bins_y,
			       min_bins_in_field,
			       threshold_hz,
			       mean_x_field,
			       mean_y_field,
			       radius_field,
			       num_bins_field,
			       -1.0);
	      max_fr=find_max(total_bins,one_place_map);
	    }
	  for(int x = 0; x < num_bins_x; x++)
	    {
	      for(int y = 0; y < num_bins_y; y++)
		{
		  cout << target_cell << ' '
		       << x << ' ' 
		       << y << ' '
		       << one_place_map[x*num_bins_y + y] << '\n'; 
		  
		}
	    }
	}
    }
  if (with_r_opt == true) // get the correlation between all pairs of maps
    {
      if (correlation_type==1)
	{// we need to modify the data so we will copy them first in a different array
	  valid_values_p1 = new double[total_bins];
	  valid_values_p2 = new double[total_bins];
	}
      num_pairs=num_possible_pairs(cell_lines);
      p1 = new int [num_pairs];
      p2 = new int [num_pairs];
      make_pairs(cell_lines,cells, p1, p2);
      for (int i = 0 ; i < num_pairs; i++)
	{
	  for (int j = 0; j < cell_lines; j++)
	    {
	      if (cells[j]==p1[i])
		{
		  map_p1=all_place_maps + (j*total_bins);
		}
	      if (cells[j]==p2[i])
		{
		  map_p2=all_place_maps + (j*total_bins);
		}
	    }
	  if (correlation_type==0)
	    { // do correlation excluding only bins at -1
	      r=correlation(prog_name, map_p1, map_p2, total_bins, -1.0);
	    }
	  if(correlation_type==1)
	    {// do correlation excluding bins with -1 and bins for which both cells are at 0
	      for (int j = 0; j < total_bins; j++)
		{
		  if (map_p1[j]<0.01&&map_p2[j]<0.01)
		    {
		      valid_values_p1[j]=-1.0;
		      valid_values_p2[j]=-1.0;
		    }
		  else
		    {
		      valid_values_p1[j]=map_p1[j];
		      valid_values_p2[j]=map_p2[j];
		    }
		}
	      r=correlation(prog_name, valid_values_p1, valid_values_p2, total_bins, -1.0);
	    }
	  cout << p1[i] << " " << p2[i] << " " << r << '\n';
	}
      if(correlation_type==1)
	{
	  delete[] valid_values_p1;
	  delete[] valid_values_p2;
	}
      delete[] p1;
      delete[] p2;
    }
  if (with_o_opt == true) // get the field overlap
    {
      num_pairs=num_possible_pairs(cell_lines);
      p1 = new int [num_pairs];
      p2 = new int [num_pairs];
      make_pairs(cell_lines,cells, p1, p2);
      for (int i = 0 ; i < num_pairs; i++)
	{
	  for (int j = 0; j < cell_lines; j++)
	    {
	      if (cells[j]==p1[i])
		{
		  map_p1=all_place_maps + (j*total_bins);
		}
	      if (cells[j]==p2[i])
		{
		  map_p2=all_place_maps + (j*total_bins);
		}
	    }
	  overlap=field_overlap(prog_name, map_p1, map_p2, total_bins, min_peak_field, percent_threshold_field);
	  cout << p1[i] << " " << p2[i] << " " << overlap << '\n';
	}
      delete[] p1;
      delete[] p2;
    }
  if (with_z_opt == true) // get the time spent in the overlapping fields
    {
      num_pairs=num_possible_pairs(cell_lines);
      p1 = new int [num_pairs];
      p2 = new int [num_pairs];
      make_pairs(cell_lines,cells, p1, p2);
      for (int i = 0 ; i < num_pairs; i++)
	{
	  for (int j = 0; j < cell_lines; j++)
	    {
	      if (cells[j]==p1[i])
		{
		  map_p1=all_place_maps + (j*total_bins);
		}
	      if (cells[j]==p2[i])
		{
		  map_p2=all_place_maps + (j*total_bins);
		}
	    }
	  overlap=time_field_overlap(prog_name, map_p1, map_p2, occ_map, total_bins, min_peak_field, percent_threshold_field);
	  cout << p1[i] << " " << p2[i] << " " << overlap << '\n';
	}
      delete[] p1;
      delete[] p2;
    }
  if(with_a_opt ==true) // print the crosscorrelation between place map
    {
      num_pairs=num_possible_pairs(cell_lines);
      p1 = new int [num_pairs];
      p2 = new int [num_pairs];
      make_pairs(cell_lines,cells, p1, p2);
      // allocate the memory for the crosscorrelation
      size_crosscorrelation_x=num_bins_x*2+1;
      size_crosscorrelation_y=num_bins_y*2+1;
      size_crosscorrelation_total=size_crosscorrelation_x*size_crosscorrelation_y;
      spatial_crosscorrelation = new double [ size_crosscorrelation_total];
      // get pointers to the right maps
      for (int i = 0 ; i < num_pairs; i++)
	{
	  for (int j = 0; j < cell_lines; j++)
	    {
	      if (cells[j]==p1[i])
		{
		  map_p1=all_place_maps + (j*total_bins);
		}
	      if (cells[j]==p2[i])
		{
		  map_p2=all_place_maps + (j*total_bins);
		}
	    }
	  // calculate the crosscorrelation
	  spatial_crosscorrelation_map(prog_name,
				       map_p1,
				       map_p2,
				       spatial_crosscorrelation, 
				       num_bins_x,
				       num_bins_y,
				       size_crosscorrelation_x,
				       size_crosscorrelation_y,
				       20);
	  // print the crosscorrelation 
	  for(int x = 0; x < size_crosscorrelation_x ; x++)
	    {
	      for(int y = 0; y < size_crosscorrelation_y; y++)
		{
		  cout << p1[i] << '_' << p2[i] << ' '
		       << x << ' ' 
		       << y << ' '
		       <<  spatial_crosscorrelation[(x*size_crosscorrelation_y) + y]
		       << '\n'; 
		}
	    }
	}
      delete[] p1;
      delete[] p2;
      delete[] spatial_crosscorrelation;
    }
  
  if(with_e_opt==true)
    { // print a map with the peak firing map in the center
      
      num_bins_x_centered_map=num_bins_x*2+1;
      num_bins_y_centered_map=num_bins_y*2+1;
      centered_map = new double [num_bins_x_centered_map*num_bins_y_centered_map*cell_lines];
      set_array_to_value (centered_map, num_bins_x_centered_map*num_bins_y_centered_map*cell_lines,-1.0);
      for(int i = 0; i < cell_lines; i++)
	{
	  target_cell = cells[i];
	  one_place_map = all_place_maps + (i*total_bins);
	  one_centered_map=centered_map+i*num_bins_x_centered_map*num_bins_y_centered_map;
	  // find the index of the peak in the map
	  peak_fr=0;
	  for(int x = 0; x < num_bins_x; x++)
	    {
	      for(int y = 0; y < num_bins_y; y++)
		{
		  if(one_place_map[((x*num_bins_y)+y)]>peak_fr)
		    {
		      peak_fr=one_place_map[((x*num_bins_y)+y)];
		      peak_x=x;
		      peak_y=y;
		    }
		} 
	    }
	  // copy the nomal map into the centered_map
	  for(int x = 0; x < num_bins_x; x++)
	    {
	      for(int y = 0; y < num_bins_y; y++)
		{
		  one_centered_map[(x+num_bins_x+1-peak_x)*num_bins_y_centered_map +(y+num_bins_y+1-peak_y)]=one_place_map[((x*num_bins_y)+y)];
		}
	    }
	  
	  for(int x = 0; x < num_bins_x_centered_map; x++)
	    {
	      for(int y = 0; y < num_bins_y_centered_map; y++)
		{
		  cout << target_cell << ' '
		       << x << ' ' 
		       << y << ' '
		       << one_centered_map[x*num_bins_y_centered_map+y] << '\n'; 
		}
	    }
	}
      delete[] centered_map;
    }
  if(with_l_opt==true)
    { // calculate the mean distance of spikes from peak firing location
      distance = new double [res_lines];
      for(int i = 0; i < cell_lines; i++)
	{
	  target_cell = cells[i];
	  one_place_map = all_place_maps + (i*total_bins);
	  peak_fr=0;
	  for(int x = 0; x < num_bins_x; x++)
	    {
	      for(int y = 0; y < num_bins_y; y++)
		{
		  if(one_place_map[((x*num_bins_y)+y)]>peak_fr)
		    {
		      peak_fr=one_place_map[((x*num_bins_y)+y)];
		      peak_x=x;
		      peak_y=y;
		    }
		} 
	    }
	  // transform the peak coordinates from bin to pixel
 	  peak_x=peak_x*pixels_per_bin_x+(pixels_per_bin_x/2);
	  peak_y=peak_y*pixels_per_bin_y+(pixels_per_bin_y/2);
	  
	  // get the distance between peak and spikes
	  num_spikes=0;	    
	  for (int j = 0; j < res_lines;j++)
	    {
	      if(clu[j]==target_cell&&x_spike[j]!=-1.0)
		{
		  distance[num_spikes]=sqrt((x_spike[j]-peak_x)*(x_spike[j]-peak_x)+(y_spike[j]-peak_y)*(y_spike[j]-peak_y));
		  num_spikes++;
		}
	    }
	  cout << target_cell << " " << mean(num_spikes,distance) << '\n';
	}
      delete[] distance;
    }
  
  if(with_j_opt==true||with_k_opt==true)// border code
    {
      // 1 identify the borders in the occupency map
      border_map = new int[total_bins]; // map
      border_x = new int [total_bins]; // list of x index for border bins
      border_y = new int [total_bins]; // list of y index for border bins
      identify_border_pixels_in_occupancy_map(occ_map,num_bins_x,num_bins_y,border_map,border_x,border_y,num_bins_border);

      if(with_j_opt)
	{ // print the borders
	  for(int x = 0; x < num_bins_x; x++)
	    {
	      for(int y = 0; y < num_bins_y; y++)
		{
		  cout << target_cell << ' '
		       << x << ' ' 
		       << y << ' '
		       <<  border_map[(x*num_bins_y) + y] << '\n'; 
		}
	    }
	}
      if(with_k_opt)
	{ // get the border score for each cell
	  
	}
      
      delete[] border_map;
      delete[] border_x;
      delete[] border_y;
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
  return 0;
}
int identify_border_pixels_in_occupancy_map(double* occ_map, int num_bins_x, int num_bins_y,int* border_map, int* border_x, int* border_y, int& num_bins_border)
{
  for(int i = 0; i < num_bins_x*num_bins_y;i++) // set border map to 0
    {border_map[i]=0;}
  num_bins_border=0;
  
  while(find_border_starting_point(occ_map, num_bins_x, num_bins_y,border_map,border_x,border_y,num_bins_border))
    {
      // recursive algorhythm! Inspired by conversation with Jozsef and Catherine in Vienna
      find_an_adjacent_border_pixel(occ_map, num_bins_x, num_bins_y,border_map,border_x,border_y,num_bins_border);
    }
  return 0;
}
int find_border_starting_point(double* occ_map, int num_bins_x, int num_bins_y,int*border_map,int*border_x,int* border_y,int& num_bins_border)
{
  for (int x = 0 ; x < num_bins_x; x++)
    {
      for (int y = 0; y < num_bins_y; y++)
	{
	  if (x!=0&&x!=num_bins_x-1&&y!=0&&y!=num_bins_y-1)
	    {  
	      
	      // a starting point could be a valid pixel, with 3 non visited pixels on right, and none on the left, or reverse
	      if((border_map[((x)*num_bins_y)+y]!=1 &&
		  occ_map[((x)*num_bins_y)+y]!=-1 &&
		  occ_map[((x-1)*num_bins_y)+y-1]==-1 &&
		  occ_map[((x-1)*num_bins_y)+y]==-1 &&
		  occ_map[((x-1)*num_bins_y)+y+1]==-1 &&
		  occ_map[((x+1)*num_bins_y)+y-1]!=-1 &&
		  occ_map[((x+1)*num_bins_y)+y]!=-1 &&
		  occ_map[((x+1)*num_bins_y)+y+1]!=-1)
		 ||
		 (border_map[((x)*num_bins_y)+y]!=1 &&
		  occ_map[((x)*num_bins_y)+y]!=-1 &&
		  occ_map[((x-1)*num_bins_y)+y-1]!=-1 &&
		  occ_map[((x-1)*num_bins_y)+y]!=-1 &&
		  occ_map[((x-1)*num_bins_y)+y+1]!=-1 &&
		  occ_map[((x+1)*num_bins_y)+y-1]==-1 &&
		  occ_map[((x+1)*num_bins_y)+y]==-1 &&
		  occ_map[((x+1)*num_bins_y)+y+1]==-1))
		{
		  border_map[(x*num_bins_y)+y]=1;
		  border_x[num_bins_border]=x;
		  border_y[num_bins_border]=y;
		  num_bins_border++;
		  return 1;
		}
	      // a border pixels could have 3 non visited pixels above, and none below, or reverse
	      if((border_map[((x)*num_bins_y)+y]!=1 &&
		  occ_map[((x)*num_bins_y)+y]!=-1 &&
		  occ_map[((x-1)*num_bins_y)+y-1]==-1 &&
		  occ_map[((x)*num_bins_y)+y-1]==-1 &&
		  occ_map[((x+1)*num_bins_y)+y-1]==-1 &&
		  occ_map[((x-1)*num_bins_y)+y+1]!=-1 &&
		  occ_map[((x)*num_bins_y)+y+1]!=-1 &&
		  occ_map[((x+1)*num_bins_y)+y+1]!=-1)
		 ||
		 (border_map[((x)*num_bins_y)+y]!=1 &&
		  occ_map[((x)*num_bins_y)+y]!=-1 &&
		  occ_map[((x-1)*num_bins_y)+y-1]!=-1 &&
		  occ_map[((x)*num_bins_y)+y-1]!=-1 &&
		  occ_map[((x+1)*num_bins_y)+y-1]!=-1 &&
		  occ_map[((x-1)*num_bins_y)+y+1]==-1 &&
		  occ_map[((x)*num_bins_y)+y+1]==-1 &&
		  occ_map[((x+1)*num_bins_y)+y+1]==-1))
		{
		  border_map[(x*num_bins_y)+y]=1;
		  border_x[num_bins_border]=x;
		  border_y[num_bins_border]=y;
		  num_bins_border++;
		  return 1;
		}
	    }
	  else
	    {// border could be a visited bin on the edge of the occ map
	      if (occ_map[(x*num_bins_y)+y]!=-1&&border_map[((x)*num_bins_y)+y]!=1)
		{
		  border_map[(x*num_bins_y)+y]=1;
		  border_x[num_bins_border]=x;
		  border_y[num_bins_border]=y;
		  num_bins_border++;
		  return 1;
		}
	    }
	}
    }
  return 0;
}

int find_an_adjacent_border_pixel(double* occ_map, int num_bins_x, int num_bins_y,int*border_map,int*border_x,int* border_y,int& num_bins_border)
{
  // look for a pixels around the last added pixel that could be a border
  for (int x = border_x[num_bins_border-1]-1;x<=border_x[num_bins_border-1]+1;x++)
    {
      for (int y = border_y[num_bins_border-1]-1;y<=border_y[num_bins_border-1]+1;y++)
	{
	
	  if(((x>0 && x<num_bins_x-1 && border_map[((x)*num_bins_y)+y]!=1 && occ_map[((x)*num_bins_y)+y]!=-1) &&
	     ((occ_map[((x-1)*num_bins_y)+y]==-1 ||
	       occ_map[((x+1)*num_bins_y)+y]==-1) ||
	      (occ_map[((x-1)*num_bins_y)+y]==-1 ||
	       occ_map[((x+1)*num_bins_y)+y]==-1)))
	     ||
	     (y>0 && y<num_bins_x-1 && border_map[((x)*num_bins_y)+y]!=1 && occ_map[((x)*num_bins_y)+y]!=-1) &&
	     (
	      (occ_map[((x)*num_bins_y)+y-1]==-1 ||
	       occ_map[((x)*num_bins_y)+y+1]==-1) ||
	      (occ_map[((x)*num_bins_y)+y-1]==-1 ||
	       occ_map[((x)*num_bins_y)+y+1]==-1))
	     )
	    {
	      border_map[(x*num_bins_y)+y]=1;
	      border_x[num_bins_border]=x;
	      border_y[num_bins_border]=y;
	      num_bins_border++;
	      find_an_adjacent_border_pixel(occ_map,num_bins_x,num_bins_y,border_map,border_x,border_y,num_bins_border);
	      // recursive search
	      return 1;
	    }
	}
    }
  return 0;
}
