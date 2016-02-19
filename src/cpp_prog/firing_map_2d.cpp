/**************************************************************
Copyright (C) 2010 Kevin Allen
firing_map_2d
Purpose: - create the firing rate map of cells 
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
  bool with_O_opt=false;
  bool with_S_opt=false;
  bool with_R_opt=false;
  bool with_v_opt=false;
  bool with_W_opt=false;
  bool with_U_opt=false;
  bool with_C_opt=false;
  bool with_B_opt=false;
  bool with_A_opt=false;
  bool with_Q_opt=false;
  string prog_name=argv[0];
  int num_shufflings=100;
  int num_arg_needed=6;
  int non_opt_arguments; // given by the user
  string cell_file_name; // list of cells
  string interval_file_name; // list of intervals
  int x_bins_opt=0;
  int y_bins_opt=0;
  int percent_threshold_field =20; // percent of the peak firing rate
  double min_peak_field=5; // in Hz
  int min_bins_in_field=10; 
  int res_sampling_rate=20000; // in Hz
  int res_samples_per_whl_sample=512; // relative to res sampling
  string pair_file_name;// correlation for map similarity 0 : all data but -1, 1 removes bins when both cells are at -1
  int number_pixels_with_O=1; // number of pixels outupt when using the -O option
  double pixels_per_cm=6;
  double burst_threshold_ms=10;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "ab:c:defi:jklmop:r:s:t:uv:w:x:y:zAB:CO:QSRWU:")) != -1)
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
	    pair_file_name=optarg;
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
	case 'U':
	  {
	    with_U_opt=true;
	    num_shufflings=atoi(optarg);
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
	case 'Q':
	  {
	    with_Q_opt=true;
	    break;
	  }
	case  'O':
	  {
	    with_O_opt=true;
	    number_pixels_with_O=atoi(optarg);
	    break;
	  }
	case 'S':
	  {
	    with_S_opt=true;
	    break;
	  }
	case 'R':
	  {
	    with_R_opt=true;
	    break;
	  }
	case 'v':
	  {
	    with_v_opt=true;
	    pixels_per_cm=atof(optarg);
	    break;
	  }
	case  'W':
	  {
	    with_W_opt=true;
	    break;
	  }
	case 'C':
	  {
	    with_C_opt=true;
	    break;
	  }
	case 'B':
	  {
	    with_B_opt=true;
	    burst_threshold_ms=atof(optarg);
	    break;
	  }
	case 'A':
	  {
	    with_A_opt=true;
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
      cerr <<"option -r, print the correlation between the maps of a list of cell pairs, arg file with list of cell pairs\n";
      cerr <<"option -U, print the correlation between a list of pairs after shifting spikes on path, does shuffling, should be used with -r but not -S\n"; 
      cerr <<"option -a, print the crosscorrelation between all possible pairs of maps\n";
      cerr <<"option -s, then give the sampling rate of the res file\n";
      cerr <<"option -w, then give the number of res samples per whl sample\n";
      cerr <<"option -o, print the percentage of field overlap between all possible pairs of maps\n";
      cerr <<"option -z, print the time in the overlapping field between all possible pairs of maps\n";
      cerr <<"option -e, print a map with the peak firing rate pixel in the middle of the map, twice the size of normal map\n";
      cerr <<"option -l, print the mean distance between peak firing rate location and the spikes\n";
      cerr <<"option -u, print the occupancy map\n";
      cerr <<"option -j, print detected borders\n";
      cerr <<"option -k, print border score as in Solstad 2008 in Science, assumes rectangular maze with horizontal and vertical walls, use with -t and -b, output: CM DM (CM-DM)/(CM+DM) num_fields\n";
      cerr <<"option -Q, print border score for a circular environment, print CM DM WVL,  use with -t and -b\n";
      cerr <<"option -O, print the firing rate in bins ordered according to the firing rate, the number of bins given as arg, if -1 is given, output all bins of the map\n";
      cerr << "option -S, shift the spike train by a minimum of 20 sec relative to original, with the end of trial wrapped to the beginning and leaving -1 where they are\n";
      cerr << "option -R, used with -m, will do shuffling after shifting spike train on path and print the output of -m\n";
      cerr << "option -v, give pixels per cm, will print the mean running speed in each pixel of the occupancy map\n";
      cerr << "option -x, give the maximum number of x bins to use in the map\n";
      cerr << "option -y, give the maximum number of y bins to use in the map\n";
      cerr << "option -W, will not set whl values so that the lowest valid value is 0\n";
      cerr << "option -C, print coherence, unsmoothed map correlated to mean of 8 surrounding bins of unsmoothed map\n";
      cerr << "option -B, only keep spikes that are part of a burst for analysis, give the number of ms that constitute a burst\n";
      cerr << "option -A, work with -B, will use randomly selected spikes with same n as number of burst spikes\n";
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
  if ( number_pixels_with_O < 1 && number_pixels_with_O != -1)
    {
      cerr << prog_name << ": number_pixels_with_O should be larger than 0 or set to -1\n";
      return(1);
    }
  if (with_O_opt==true&& with_m_opt==true)
    {
      cerr << prog_name << ": option -O can't be used with -m\n";
      return(1);
    }
  if(with_R_opt==true&& with_m_opt==false)
    {
      cerr << prog_name <<": option -R should be used with -m\n";
      return(1);
    }
  if(with_v_opt==true)
    {
      if(with_m_opt==true || with_f_opt== true  || with_d_opt == true || with_r_opt == true || 
	 with_a_opt == true || with_o_opt == true || with_z_opt == true || with_e_opt == true || 
	 with_l_opt == true || with_u_opt == true || with_j_opt == true || with_k_opt == true ||
	 with_O_opt == true || with_S_opt == true || with_R_opt == true) 
	{
	  cerr << prog_name <<": option -v should not be used with the following options: mfdraozelujkOSR\n";
	  return(1);
	}
    }
  if(with_C_opt==true)
    {
      if(with_f_opt==true || with_t_opt==true || with_d_opt==true ||
	 with_m_opt==true || with_r_opt==true || with_U_opt==true || with_a_opt==true || with_W_opt==true ||
	 with_o_opt==true || with_z_opt==true || with_e_opt==true || with_l_opt==true || with_u_opt==true ||
	 with_j_opt==true || with_k_opt==true || with_O_opt==true || with_R_opt==true || with_v_opt==true || 
	 with_m_opt==true)
      {
	cerr << prog_name <<": option -C should not be used with the following options: ftdmrUaWozelujkORvm\n";
	return(1);
      }
    }
  
  if (with_U_opt)
    {
      if(with_r_opt==false)
	{
	  cerr << prog_name <<": option -U should be used with -r\n";
	  return(1);
	}
      if(with_S_opt==true)
	{
	  cerr << prog_name <<": option -U should not be used with -S\n";
	  return(1);
	}
    }
  if(with_B_opt)
    {
      if(burst_threshold_ms<=0)
	{
	  cerr << prog_name <<": option -B, the threshold for burst should be larger or equal to 0 but was " << burst_threshold_ms << "\n";
	  return(1);
	}
    }
  if(with_A_opt==true && with_B_opt==false)
    {
      cerr << prog_name <<": option -A only makes sense with option -B\n";
      return(1);
    }

  if(with_k_opt==true && with_Q_opt==true)
    {
      cerr << prog_name << ": option -k does not work with -Q\n";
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
  int first_line_clu;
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
  
  int* border_map = NULL;
  int* border_x = NULL;
  int* border_y = NULL;
  int num_bins_border;
  double* rad_map =NULL;
  int* wall_id = NULL;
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
  int* p1=NULL;
  int* p2=NULL;
  double* map_p1=NULL;
  double* map_p2=NULL;
  double r;
  double overlap;
   double* spatial_crosscorrelation;
  int size_crosscorrelation_x;
  int size_crosscorrelation_y;
  int size_crosscorrelation_total;


  // variables for the map centered on the peak
  double* centered_map;
  double* one_centered_map;
  int num_bins_x_centered_map;
  int num_bins_y_centered_map;
  int peak_x=0;
  int peak_y=0;
  double peak_fr;

  // variable for the border score
  double max_possible_distance_to_border;
  double sum_firing_rate_in_fields;

  // variables to calculate the mean distance of spikes from peak firing rate
  double* distance_spike;
  int num_spikes;

  //variables to construct histogram of firing rate ranked according to firing rate
  double* histo_ranked_fr=NULL;

  // variables for shifting the res and clu values 
  int min_shift_ms=20000;

  // shuffling variables
  double* info_score;
  double* spa_score;
  double* peak_firing_rate;
  double* standard_deviation_score;
  double* sparsity_shuffling;
  double* information_score_shuffling;
  double* peak_rate_shuffling;
  double* standard_deviation_shuffling;
  int* res_cp;
  int* clu_cp;

  // variables for speed matrix
  double* speed_map;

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

  if(with_r_opt)// read the pair file
    {
      if(! file_length(prog_name,pair_file_name, num_pairs))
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
      p1 = new int [num_pairs];
      p2 = new int [num_pairs];
      if(! read_two_columns_file(prog_name, pair_file_name, p1,p2, num_pairs))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] x_whl;
	  delete[] y_whl;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] p1;
	  delete[] p2;
	  return 1;
	}
    }


  ////////////////////////////////////////////////
  //// keep only spikes that are in a burst /////
  ///////////////////////////////////////////////
  if(with_B_opt)
    { // modify clu res res_lines to keep only burst
      if(with_A_opt)
	res_lines=keed_random_spikes_as_burst(res,clu,res_lines,first_line_clu,res_sampling_rate,burst_threshold_ms);
      else
	res_lines=keed_spikes_withing_burst(res,clu,res_lines,res_sampling_rate,burst_threshold_ms);      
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
      delete[] start_interval;
      delete[] end_interval;
      delete[] p1;
      delete[] p2;
      return(1);
    }



  /////////////////////////////////////////////////////
  //// assigned the memory to make the firing maps ////
  /////////////////////////////////////////////////////
  x_spike = new double[res_lines];
  y_spike = new double[res_lines];
  occ_map = new double[total_bins];
  all_place_maps = new double[total_bins * num_cells];
  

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
    
  ///////////////////////////////////////////////////////////////////////////////////////////////////////////
  ///      the rest depends on the options given by user               /////////
  ///////////////////////////////////////////////////////////////////////////////////////////////////////////
  if (with_f_opt==false && with_d_opt == false && with_m_opt == false && with_r_opt == false&& with_o_opt==false && with_t_opt==false && with_z_opt == false&&with_a_opt==false&&with_e_opt==false&&with_l_opt==false&&with_u_opt==false&&with_j_opt==false&&with_k_opt==false&&with_O_opt==false&&with_v_opt==false&&with_U_opt==false&&with_C_opt==false&&with_Q_opt==false) // print the place maps by default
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

  if(with_v_opt==true) // print the speed map
    {
      speed_map = new double[total_bins];
      mean_speed_map(prog_name,
		     num_bins_x,
		     num_bins_y, 
		     pixels_per_bin_x,
		     pixels_per_bin_y,
		     total_bins,
		     x_whl,
		     y_whl,
		     whl_lines,
		     start_interval,
		     end_interval,
		     interval_lines,
		     speed_map,
		     ms_per_sample,
		     res_samples_per_whl_sample,
		     res_sampling_rate,
		     smoothing_factor,
		     pixels_per_cm);
  
      if(with_c_opt==true)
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
      			   <<  speed_map[((x*num_bins_y) + y)] << '\n'; 
      		    }
      		}
      	    }
      	}
      else
      	{
      	  for(int x = 0; x < num_bins_x; x++)
      	    {
      	      for(int y = 0; y < num_bins_y; y++)
      		{
      		  cout << x << ' ' 
      		       << y << ' '
      		       <<  speed_map[((x*num_bins_y)+y)] << '\n'; 
      		}
      	    }
      	}
      delete[] speed_map;
    }
  if (with_u_opt==true) // print the occupancy map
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
      if(with_R_opt==false)
	{
	  info_score = new double [cell_lines];
	  spa_score = new double [cell_lines];
	  peak_firing_rate = new double [cell_lines];
	  standard_deviation_score = new double [cell_lines];
	  for(int i = 0; i < cell_lines ; i++)
	    {
	      target_cell = cells[i];
	      // use a pointer to place give the address for each cell
	      one_place_map=all_place_maps + (i*total_bins);
	      info_score[i]=information_score (prog_name,
					       one_place_map,
					       occ_map,
					       total_bins);


	      

	      spa_score[i]=sparsity_score (prog_name,
					   one_place_map,
					   occ_map,
					   total_bins);
	      peak_firing_rate[i]=find_max(total_bins, one_place_map);
	      standard_deviation_score[i]=standard_deviation(total_bins,one_place_map,-1.0);
	    }
	  for(int i = 0; i < cell_lines ; i++)
	    {
	      target_cell = cells[i];
	      cout << target_cell 
		   << " " 
		   << info_score[i] << " "
		   << spa_score[i] << " "
		   << peak_firing_rate[i] << " " 
		   << standard_deviation_score[i] << "\n";
	    }
	  delete[] info_score;
	  delete[] spa_score;
	  delete[] peak_firing_rate;
	  delete[] standard_deviation_score;
	}
      if(with_R_opt==true)
	{
	  // do some shuffling
	  srand((unsigned)time(0));
	  sparsity_shuffling = new double[cell_lines];
	  information_score_shuffling = new double[cell_lines];
	  peak_rate_shuffling= new double[cell_lines];
	  standard_deviation_shuffling = new double[cell_lines];
	  res_cp = new int[res_lines];
	  clu_cp = new int[clu_lines];
	  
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
	      for(int i = 0; i < cell_lines; i++)
		{
		  one_place_map=all_place_maps + (i *total_bins);
		  information_score_shuffling[i]=information_score (prog_name,
								    one_place_map,
								    occ_map,
								    total_bins);
		  sparsity_shuffling[i]=sparsity_score (prog_name,
									one_place_map,
									occ_map,
									total_bins);
		  peak_rate_shuffling[i]=find_max(total_bins, one_place_map);
		  standard_deviation_shuffling[i]=standard_deviation(total_bins,one_place_map,-1.0);
		}
	      for(int i = 0; i < cell_lines ; i++)
		{
		  target_cell = cells[i];
		  cout << target_cell 
		       << " " 
		       << information_score_shuffling[i] << " "
		       << sparsity_shuffling[i] << " "
		       << peak_rate_shuffling[i] << " " 
		       << standard_deviation_shuffling[i] << "\n";
		}
	    }
	  delete[] sparsity_shuffling;
	  delete[] information_score_shuffling;
	  delete[] peak_rate_shuffling;
	  delete[] standard_deviation_shuffling;
	  delete[] res_cp;
	  delete[] clu_cp;
	}
    }
  if(with_C_opt==true)//print coherence
    {
      // we need a map without any smoothing
      double* occ_map_nos = new double[total_bins];
      double* all_place_maps_nos = new double[total_bins * num_cells];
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
			       occ_map_nos,
			       all_place_maps_nos,
			       ms_per_sample,
			       res_samples_per_whl_sample,
			       0); // no smoothing!
      for(int i = 0; i < cell_lines; i++)
	{
	  target_cell = cells[i];
	  // use a pointer to place give the address for each cell in the non-smoothed map
	  one_place_map = all_place_maps_nos + (i*total_bins);
	  r=spatial_coherence(prog_name,one_place_map,num_bins_x,num_bins_y,-1.0);
	  cout << target_cell << " " << r << "\n"; 
	}
      delete[] occ_map_nos;
      delete[] all_place_maps_nos;
    }
  if (with_f_opt==true) // do the field detection for the map and then output the data relative to fields
    {
      int valid_bins = 0;
      // get number of bins not at -1 in occupancy map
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
      map_p1=NULL;
      map_p2=NULL;
      if(with_U_opt==false) // no shuffling
	{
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
	      r=correlation(prog_name, map_p1, map_p2, total_bins, -1.0); // not taking into account -1.0
	      cout << p1[i] << " " << p2[i] << " " << r << '\n';
	    }
	}
      else // do some shuffling and print the correlation between maps
	{ // note that the firing association in time between the pairs of cells are preserved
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
		  r=correlation(prog_name, map_p1, map_p2, total_bins, -1.0); // not taking into account -1.0
		  cout << p1[i] << " " << p2[i] << " " << r << '\n';
		}
	    }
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
      distance_spike = new double [res_lines];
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
		  distance_spike[num_spikes]=sqrt((x_spike[j]-peak_x)*(x_spike[j]-peak_x)+(y_spike[j]-peak_y)*(y_spike[j]-peak_y));
		  num_spikes++;
		}
	    }
	  cout << target_cell << " " << mean(num_spikes,distance_spike) << '\n';
	}
      delete[] distance_spike;
    }
  
  if(with_j_opt==true || with_k_opt==true || with_Q_opt==true)// border code
    {
      // 1) identify the borders in the occupancy map
      border_map = new int[total_bins]; // map
      border_x = new int [total_bins]; // list of x index for border bins
      border_y = new int [total_bins]; // list of y index for border bins
      identify_border_pixels_in_occupancy_map(occ_map,num_bins_x,num_bins_y,border_map,border_x,border_y,num_bins_border);


      if(with_k_opt==true)
	{
	  // 2) identify the four walls, remove border pixels that are not next to one of the 4 walls
	  wall_id = new int[num_bins_border];
	  assign_wall_to_border_pixels(prog_name,num_bins_x, num_bins_y, border_x, border_y, num_bins_border, wall_id,border_map);
	}

      /// print the borders that were detected
      if(with_j_opt)
	{ 
	  if(with_Q_opt==false) // square borders
	    {
	      for(int x = 0; x < num_bins_x; x++)
		{
		  for(int y = 0; y < num_bins_y; y++)
		    {
		      if (border_map[(x*num_bins_y) + y] == 0)
			{
			  cout <<0 << ' '
			       << x << ' ' 
			       << y << ' '
			       <<  0  << '\n'; // occ_map[(x*num_bins_y) + y] << '\n'; 
			}
		    }
		}
	      for(int i = 0; i < num_bins_border; i++)
		{
		  cout << 0 << " " << border_x[i] << " " << border_y[i] << " " << wall_id[i]+1 << '\n';
		}
	    }

	  if(with_Q_opt==true) // circular borders
	    {
	      for(int x = 0; x < num_bins_x; x++)
		{
		  for(int y = 0; y < num_bins_y; y++)
		    {
		      if (border_map[(x*num_bins_y) + y] == 0)
			{
			  cout <<0 << ' '
			       << x << ' ' 
			       << y << ' '
			       <<  0  << '\n'; // occ_map[(x*num_bins_y) + y] << '\n'; 
			}
		    }
		}
	      for(int i = 0; i < num_bins_border; i++)
		{
		  cout << 0 << " " << border_x[i] << " " << border_y[i] << " " << 1 << '\n';
		}
	    }
	}

            
      if(with_k_opt)
	{ // calculate the border score in a rectangular box for each cell

	  // for each valid pixel in occ_map, find the closest distance to a border pixel, get the largest closest distance
	  double min_distance_one_pixel=0;
	  double dist=0;
	  int number_fields_detected=0;
	  double* bin_distance_to_nearest_border = new double[total_bins];
	  double CM=0;
	  double max_CM=0;
	  double DM=0;
	  int num_pixels_one_wall;
	  int pixels_covered_one_wall;
	  double* one_field_map; // rate of one firing field
	  double* all_fields_map; // rate of all firing fields
	  double* detection_map; // where fields get set to -1
	  double max_fr_remaining=0;

	  one_field_map = new double[total_bins];
	  all_fields_map = new double[total_bins];
	  detection_map = new double[total_bins];

	  max_possible_distance_to_border=0;
	  for(int x = 0; x < num_bins_x; x++)
	    {
	      for(int y = 0; y < num_bins_y; y++)
		{
		  if (occ_map[(x*num_bins_y) + y] != -1)
		    {
		      min_distance_one_pixel=num_bins_x+num_bins_y;
		      for (int i = 0; i < num_bins_border; i++)
			{
			  dist=distance(x,y,border_x[i],border_y[i]);
			  if(dist<min_distance_one_pixel)
			    {
			      min_distance_one_pixel=dist;
			    }
			}
		      if(min_distance_one_pixel>max_possible_distance_to_border)
			{
			  max_possible_distance_to_border=min_distance_one_pixel;
			}
		    }
		}
	    }

	  for(int i = 0; i < cell_lines; i++)
	    { // for each cell, 

	      max_CM=0;
	      target_cell = cells[i];
	      //cerr << "cell: " << target_cell << '\n';
	      one_place_map = all_place_maps + (i*total_bins);	      
	      for(int j = 0; j < total_bins; j++)
		{
		  one_field_map[j] =-1.0;
		  all_fields_map[j] =-1.0;
		  detection_map[j]=one_place_map[j];
		}

	      // calculate the maximum CM
	      max_fr=find_max(total_bins,detection_map);
	      max_fr_remaining=max_fr;
	      threshold_hz = max_fr*percent_threshold_field/100;
	      number_fields_detected=0;
	      //	      cerr << "max fr: " << max_fr << '\n';
	      while(max_fr_remaining>=threshold_hz)
		{
		  //		  cerr << "detect field with peak rate " << max_fr << '\n';
	 	  detect_one_field(detection_map,
				   num_bins_x,
				   num_bins_y,
				   min_bins_in_field,
				   threshold_hz,
				   mean_x_field,
				   mean_y_field,
				   radius_field,
				   num_bins_field,
				   -1.0,
				   one_field_map);
		  if (mean_x_field != -1)
		    {// valid field detected

		      number_fields_detected++;
		      // copy the field to the all field maps
		      for(int k=0; k < total_bins;k++)
			{
			  if(one_field_map[k]!=-1.0)
			    all_fields_map[k]=one_field_map[k];
			}
		      
		      // get the fraction of pixels along a wall that was occupied by the field.
		      for(int k =0; k < 4; k++) // for the 4 walls
			{
			  num_pixels_one_wall=0;
			  pixels_covered_one_wall=0;
			  // number of pixels for this wall
			  for(int m =0; m < num_bins_border; m++)
			    {
			      if(wall_id[m]==k)
				num_pixels_one_wall++;
			    }
			  // number of occupied wall pixels
			  for(int m =0; m < num_bins_border; m++)
			    {
			      if(wall_id[m]==k)
				if(one_field_map[(border_x[m]*num_bins_y)+border_y[m]]!=-1.0)
				  pixels_covered_one_wall++;
			    }
			  
			  if(num_pixels_one_wall!=0)
			    CM=(double)pixels_covered_one_wall/(double)num_pixels_one_wall;
			  else
			    CM=0;

			  if(CM>max_CM)
			    max_CM=CM;
			  //			  cerr << "wall " << k << " num_pix:" << num_pixels_one_wall << " cov_pix:" << pixels_covered_one_wall << " CM:" << CM << " fieldsize:" << num_bins_field << '\n'; 
			}
		    }
		  max_fr_remaining=find_max(total_bins,detection_map);
		}
	      CM=max_CM;
	      //cerr << "max_CM:" << max_CM << '\n';
	      
	      // calculate DM
	      sum_firing_rate_in_fields=sum(total_bins,all_fields_map,-1.0);
	      DM=0;
	      for(int x = 0; x < num_bins_x; x++)
		{
		  for(int y = 0; y < num_bins_y; y++)
		    {
		      if (all_fields_map[(x*num_bins_y) + y] != -1.0)// field bin
			{
			  // find the closest distance to a border
			  min_distance_one_pixel=num_bins_x+num_bins_y;
			  for (int j = 0; j < num_bins_border; j++)
			    {
			      dist=distance(x,y,border_x[j],border_y[j]);
			      if(dist<min_distance_one_pixel)
				{
				  min_distance_one_pixel=dist;
				}
			    }
			  //  cerr << min_distance_one_pixel << " " << max_possible_distance_to_border << " " << one_place_map[(x*num_bins_y)+y] << '\n';
			  DM+=(min_distance_one_pixel/max_possible_distance_to_border)*one_place_map[(x*num_bins_y) + y];
			}
		    }
		}
	      DM=DM/sum_firing_rate_in_fields;
	      if(number_fields_detected>0)
		cout << target_cell << " " << CM << " " << DM << " " << (CM-DM)/(CM+DM) << " " << number_fields_detected << '\n';      
	      else
		cout << target_cell << " " << -2.0 << " " << -2.0 << " " << -2.0 << " " << number_fields_detected << '\n';      
	    }
	  delete[] bin_distance_to_nearest_border;
	  delete[] one_field_map;
	  delete[] all_fields_map;
	  delete[] detection_map;
	  delete[] wall_id;
        }
  

      if(with_Q_opt==true)
	{ // calculate the border score in a circular environment

	  // for each valid pixel in occ_map, find the closest distance to a border pixel, get the largest closest distance
	  double min_distance_one_pixel=0;
	  double dist=0;
	  int number_fields_detected=0;
	  double* bin_distance_to_nearest_border = new double[total_bins];
	  double CM=0;
	  double max_CM=0;
	  double DM=0;
	  double WVL=0;
	  int pixels_covered_one_wall;
	  double* one_field_map; // rate of one firing field
	  double* all_fields_map; // rate of all firing fields
	  double* detection_map; // where fields get set to -1
	  double max_fr_remaining=0;

	  one_field_map = new double[total_bins];
	  all_fields_map = new double[total_bins];
	  detection_map = new double[total_bins];

	  max_possible_distance_to_border=0;
	  for(int x = 0; x < num_bins_x; x++)
	    {
	      for(int y = 0; y < num_bins_y; y++)
		{
		  if (occ_map[(x*num_bins_y) + y] != -1)
		    {
		      min_distance_one_pixel=num_bins_x+num_bins_y;
		      for (int i = 0; i < num_bins_border; i++)
			{
			  dist=distance(x,y,border_x[i],border_y[i]);
			  if(dist<min_distance_one_pixel)
			    {
			      min_distance_one_pixel=dist;
			    }
			}
		      if(min_distance_one_pixel>max_possible_distance_to_border)
			{
			  max_possible_distance_to_border=min_distance_one_pixel;
			}
		    }
		}
	    }

	  //	  cerr << "number of border pixels:" << num_bins_border << '\n';
	  //cerr << "max_possible_distance_to_border:" << max_possible_distance_to_border << '\n';
	    
	  for(int i = 0; i < cell_lines; i++)
	    { // for each cell, 

	      max_CM=0;
	      target_cell = cells[i];
	      //  cerr << "cell: " << target_cell << '\n';
	      one_place_map = all_place_maps + (i*total_bins);	      
	      for(int j = 0; j < total_bins; j++)
		{
		  one_field_map[j] =-1.0;
		  all_fields_map[j] =-1.0;
		  detection_map[j]=one_place_map[j];
		}

	      // calculate the maximum CM
	      max_fr=find_max(total_bins,detection_map);
	      max_fr_remaining=max_fr;
	      threshold_hz = max_fr*percent_threshold_field/100;
	      number_fields_detected=0;
	      // cerr << "max fr: " << max_fr << '\n';
	      while(max_fr_remaining>=threshold_hz)
		{
		  //  cerr << "detect field with peak rate " << max_fr << '\n';
	 	  detect_one_field(detection_map,
				   num_bins_x,
				   num_bins_y,
				   min_bins_in_field,
				   threshold_hz,
				   mean_x_field,
				   mean_y_field,
				   radius_field,
				   num_bins_field,
				   -1.0,
				   one_field_map);
		  if (mean_x_field != -1)
		    {// valid field detected
		      number_fields_detected++;
		      // copy the field to the all field maps
		      for(int k=0; k < total_bins;k++)
			{
			  if(one_field_map[k]!=-1.0)
			    all_fields_map[k]=one_field_map[k];
			}
		      
		      //  cerr << "number of fields detected:" << number_fields_detected << '\n';

		      // get the fraction of pixels on the border that are occupied by one field

		      // number of occupied wall pixels
		      pixels_covered_one_wall=0;
		      for(int m =0; m < num_bins_border; m++)
			{
			  if(one_field_map[(border_x[m]*num_bins_y)+border_y[m]]!=-1.0)
			    pixels_covered_one_wall++;
			}
			  
		      // cerr << "number pixels on border:" << pixels_covered_one_wall << '\n';
		      if(pixels_covered_one_wall!=0)
			CM=(double)pixels_covered_one_wall/ ((double)num_bins_border); // this is different from rectangular
		      else
			CM=0;
		      if(CM>max_CM)
			max_CM=CM;

		    }
		  max_fr_remaining=find_max(total_bins,detection_map);
		}
	      CM=max_CM;
	      //  cerr << "max_CM:" << max_CM << '\n';
	      
	      // calculate DM
	      sum_firing_rate_in_fields=sum(total_bins,all_fields_map,-1.0);
	      DM=0;
	      for(int x = 0; x < num_bins_x; x++)
		{
		  for(int y = 0; y < num_bins_y; y++)
		    {
		      if (all_fields_map[(x*num_bins_y) + y] != -1.0)// field bin
			{
			  // find the closest distance to a border
			  min_distance_one_pixel=num_bins_x+num_bins_y;
			  for (int j = 0; j < num_bins_border; j++)
			    {
			      dist=distance(x,y,border_x[j],border_y[j]);
			      if(dist<min_distance_one_pixel)
				{
				  min_distance_one_pixel=dist;
				}
			    }
			  //  cerr << min_distance_one_pixel << " " << max_possible_distance_to_border << " " << one_place_map[(x*num_bins_y)+y] << '\n';
			  DM+=(min_distance_one_pixel/max_possible_distance_to_border)*one_place_map[(x*num_bins_y) + y];
			}
		    }
		}
	      DM=DM/sum_firing_rate_in_fields;


	      // calculate the vector length of the all_fields_map relative to the center of the occupancy map
	      // weighted with the firing rate of each pixel
	      
	      //1 get the angle for each bin
	      rad_map = new double[num_bins_x*num_bins_y];
	      for(int i = 0; i < num_bins_x*num_bins_y;i++)
		rad_map[i]=-1.0;
	      double x_center=num_bins_x/2.0;
	      double y_center=num_bins_y/2.0;
	      for(int x = 0; x < num_bins_x; x++)
		for(int y = 0; y < num_bins_y; y++)
		  if(one_place_map[(x*num_bins_y)+y]!=-1.0)
		    {
		      rad_map[(x*num_bins_y)+y]=direction(x_center,y_center,x,y);
		    }

	      //2 call a function to get a weighted vector length
	      WVL=mean_vector_length_weighted(prog_name,rad_map,all_fields_map,num_bins_x*num_bins_y);
	      
	      if(number_fields_detected>0)
		cout << target_cell << " " << CM << " " << DM << " " << WVL << '\n';      
	      else
		cout << target_cell << " " << -2.0 << " " << -2.0 << " " << -2.0 << '\n';      
	    }
	  delete[] bin_distance_to_nearest_border;
	  delete[] one_field_map;
	  delete[] all_fields_map;
	  delete[] detection_map;
	  delete[] rad_map;
	}
 
      delete[] border_map;
      delete[] border_x;
      delete[] border_y;
    }
  

  if(with_O_opt==true)
    {
      // print the firing rate in a histogram, with the bins ranked according to firing rate
      if (number_pixels_with_O!=-1)
	{
	  histo_ranked_fr = new double[number_pixels_with_O]; // the resulting histogram
	}
      int valid_pixel_count;
      for(int i = 0; i < cell_lines; i++)
	{
	  target_cell = cells[i];
	  one_place_map=all_place_maps + (i*total_bins);
	  // sort firing rate according to firing rate
	  qsort (one_place_map,total_bins, sizeof(one_place_map[0]),comparison_function_double);
	  valid_pixel_count=0;
	  
	  if(number_pixels_with_O==-1)
	    {// plot all the bins with valid firing rate
	      for(int x = 0; x < total_bins; x++)
		{
		  if(one_place_map[x]!=-1)
		    {
		      cout << target_cell << ' '
			   << valid_pixel_count << ' ' 
			   <<  one_place_map[x] << '\n'; 
		      valid_pixel_count++;
		    }
		}
	    }
	  else
	    {
	      // resample the firing rate so you have the right number of pixels
	      // calculate the number of valid pixels
	      for(int x = 0; x < total_bins; x++)
		{
		  if(one_place_map[x]!=-1)
		    {
		      valid_pixel_count++;
		    }
		}
	      one_place_map=all_place_maps + (i*total_bins)+(total_bins-valid_pixel_count); // so that map point to valid data
	      if(valid_pixel_count<number_pixels_with_O)
		{
		  cerr << prog_name << ": the number of valid pixel is below the number of pixels to use with -O.\n";
		  if (number_pixels_with_O!=-1)
		    {
		      delete[] histo_ranked_fr;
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
		    return 1;
		}
	      double map_pixels_per_histo_bin=(double)valid_pixel_count/(double)number_pixels_with_O;
	      int pre,post;
	      double proportion,point;
	      for(int x = 0; x < number_pixels_with_O;x++)
		{ // interpolate the value
		  point=map_pixels_per_histo_bin*x;
		  pre=int(point);
		  post=pre+1;
		  proportion=point-(double)pre;
		  histo_ranked_fr[x]=one_place_map[pre]+((one_place_map[post]-one_place_map[pre])*proportion);
		}
	      for(int x = 0; x < number_pixels_with_O;x++)
		{
		  cout << target_cell << ' ' << x << ' '  << histo_ranked_fr[x] <<  "\n";
		}
	    }
	}
      if (number_pixels_with_O!=-1)
	{
	  delete[] histo_ranked_fr;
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
  return 0;
}
