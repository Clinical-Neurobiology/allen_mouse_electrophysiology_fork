/**************************************************************
Copyright (C) 2013 Kevin Allen
spike_triggered_spatial_crosscorrelation
Purpose: - create the spatial crosscorrelation taking only into account spikes
                 with a maximum inter-spike interval
         - print cross firing_maps
         - print grid score
         - print spatial autocorrelation of cross firing maps
         - print sparsity map
Compile:g++ -Wall -g -o spike_triggered_spatial_crosscorrelation spike_triggered_spatial_crosscorrelation.cpp ../../lib/libelectro.a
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
  bool with_a_opt=false;
  bool with_m_opt=false;
  bool with_W_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=8;
  double field_threshold=0.2;
  int non_opt_arguments; // given by the user
  string pair_file_name; // list of pair
  string interval_file_name; // list of intervals
  int res_sampling_rate=20000; // in Hz
  int res_samples_per_whl_sample=512; // relative to res sampling
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "c:i:g:ams:w:")) != -1)
    {
      switch (opt)
	{
	case  'c':
	  {
	    with_c_opt=true;
	    pair_file_name=optarg;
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
	case 'w':
	  {
	    res_samples_per_whl_sample=atoi(optarg);
	    break;
	  }

	case 'W':
	  {
	    with_W_opt=true;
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
      cerr <<"option -c, then give the name of a file with list of cell pairs\n";
      cerr <<"option -i, then give the name of a file with a list of intervals\n";
      cerr <<"option -g, will print the grid score of the spike_triggered_firing_map\n";
      cerr <<"option -a, will print the spatial autocorrelation of the spike triggered firing map\n";
      cerr <<"option -m, will print sparsity peak_rate\n";
      cerr <<"option -s, give the sampling rate\n";
      cerr << "option -W, will set whl values so that the lowest valid value is 0\n";
      cerr <<"option -w, give the res samples per whl sample\n";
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

  if((with_g_opt==true|| with_a_opt==true)&&(pixels_per_bin_x != pixels_per_bin_y))
    {
      cerr << prog_name << ": with -g or -a pixels_per_bin_x should be equal to pixels_per_bin_y\n";
      return(1);
      
    }


    
  // pointers to array for the data of the files
  int* res;
  int* clu;
  int* pair1; // cell list
  int* pair2;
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
  int pair_lines = 0;
  int interval_lines = 0;
  
  // pointers to arrays to store the different maps
  double* all_occ_maps;
  double* one_occ_map;
  double* one_place_map;
  double* all_place_maps;
  double* all_auto_maps=NULL;
  double* one_auto_map;
  int target_cell1; // clu no
  int target_cell2;
  double* spa_score;
  double* peak_firing_rate;
  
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
  ////// read the pair list file if needed/////
  ////////////////////////////////////////////////////////////
  if (with_c_opt==true)
    {
     if(! file_length(prog_name,pair_file_name, pair_lines))
       {
	 delete[] res;
	 delete[] clu;
	 delete[] x_whl;
	 delete[] y_whl;
	 return 1;
       }
     pair1 = new int [pair_lines];
     pair2 = new int [pair_lines];

     if(! read_two_columns_file(prog_name, 
				pair_file_name, 
				pair1, pair2, 
				pair_lines))
       {
	 delete[] res;
	 delete[] clu;
	 delete[] x_whl;
	 delete[] y_whl;
	 delete[] pair1;
	 delete[] pair2;
	 return 1;
       }
   }
 else // process all possible pairs
   {
     pair_lines= num_possible_pairs(num_cells);
     pair1 = new int [pair_lines];
     pair2 = new int [pair_lines];
     make_pairs(num_cells, pair1, pair2);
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
	  delete[] pair1;
	  delete[] pair2;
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
	  delete[] pair1;
	  delete[] pair2;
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
      delete[] pair1;
      delete[] pair2;
      delete[] x_whl;
      delete[] y_whl;
      delete[] start_interval;
      delete[] end_interval;
      return 1;
    }
  
  
  ////////////////////////////////////////////////////////////////////////////////////////////////
  ////// calculate the size of the spatial crosscorrelation ////////////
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
  all_occ_maps = new double[total_bins * pair_lines]; // one occ per cell
  all_place_maps = new double[total_bins * pair_lines]; // one maps per cell
  

  create_place_cross_firing_maps_spike_triggered(prog_name,
						 num_bins_x,
						 num_bins_y, 
						 pixels_per_bin_x,
						 pixels_per_bin_y,
						 total_bins,
						 pair1,
						 pair2,
						 pair_lines,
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
    

  
  if(with_g_opt==false&&with_m_opt==false&&with_a_opt==false)
    {
      for(int i = 0; i < pair_lines; i++)
  	{
  	  target_cell1 = pair1[i];
	  target_cell2 = pair2[i];
  	  for(int x = 0; x < num_bins_x; x++)
  	    {
  	      for(int y = 0; y < num_bins_y; y++)
  		{
  		  cout << target_cell1 << '_' << target_cell2 <<  ' ' 
  		       << x << ' ' 
  		       << y << ' '
  		       <<  all_place_maps[((x*num_bins_y) + y)
  					  + (total_bins * i)] << '\n'; 
  		}
  	    }
  	}
    }
  
  if(with_g_opt||with_a_opt)
    {
      auto_num_bins_x = (num_bins_x*2)+1; 
      auto_num_bins_y = (num_bins_y*2)+1;
      auto_total_bins = auto_num_bins_x * auto_num_bins_y;
      all_auto_maps = new double[auto_total_bins * pair_lines];

      // to get a grid score, we need first to calculate a spatial autocorrelation of the crosscorrelation rate map
      for(int i = 0; i < pair_lines; i++)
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
					     20);
	}
    }
  if(with_a_opt)
    {
      for(int i = 0; i < pair_lines; i++)
	{
	  target_cell1 = pair1[i];
	  target_cell2 = pair2[i];
	  for(int x = 0; x < auto_num_bins_x; x++)
	    {
	      for(int y = 0; y < auto_num_bins_y; y++)
		{
		  cout << target_cell1 << '_' << target_cell2 << ' ' 
		       << x << ' ' 
		       << y << ' ' 
		       <<  all_auto_maps[((x*auto_num_bins_y) + y)
					 + (auto_total_bins * i)] << '\n'; 
		}
	    }
	}
    }
  

   if(with_g_opt)
   {
     for(int i = 0; i < pair_lines; i++)
       {       
	 // print the grid score
	 one_auto_map = all_auto_maps + (i*auto_total_bins);
	 target_cell1 = pair1[i];
	 target_cell2 = pair2[i];
	 cout << target_cell1 << "_" << target_cell2 << " " 
	      << gridness_score(prog_name,
				one_auto_map,
				auto_num_bins_x,
				auto_num_bins_y,
				pixels_per_bin_x, //
				40., // number of fields to detect
				10, //min_num_bins_per_field
				field_threshold,
				2, // rotation_degree (not used in function)
				-2.0) << '\n';
       }
   }
   
   if (with_m_opt) // print clu sparsity fr_at_peak for each map
     {
       // info score not used because it would need a spike_triggered position values
       spa_score = new double [pair_lines];
       peak_firing_rate = new double [pair_lines];
       for(int i = 0; i < pair_lines ; i++)
	 {
	   target_cell1 = pair1[i];
	   target_cell2 = pair2[i];
	   
	   // use a pointer to place give the address for each cell
	   one_place_map=all_place_maps + (i*total_bins);
	   one_occ_map=all_occ_maps+(i*total_bins);
	   spa_score[i]=sparsity_score (prog_name,
					one_place_map,
					one_occ_map,
					total_bins);
	   peak_firing_rate[i]=find_max(total_bins, one_place_map);
	 }
       for(int i = 0; i < pair_lines ; i++)
	 {
	   target_cell1 = pair1[i];
	   target_cell2 = pair2[i];
	   cout << target_cell1 << "_" << target_cell2 << " "  << spa_score[i] << " " << peak_firing_rate[i] << '\n';
	 }
       delete[] spa_score;
       delete[] peak_firing_rate;
     }

   if(with_a_opt|| with_g_opt)
     {
       delete[] all_auto_maps;
     }
   
  delete[] res;
  delete[] clu;
  delete[] x_whl;
  delete[] y_whl;
  delete[] pair1;
  delete[] pair2;
  delete[] x_spike;
  delete[] y_spike;
  delete[] all_occ_maps;  
  delete[] all_place_maps;
  delete[] start_interval;
  delete[] end_interval;
  return 0;
}
