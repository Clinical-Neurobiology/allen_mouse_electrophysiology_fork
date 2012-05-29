/**************************************************************
Copyright (C) 2010 Kevin Allen
firing_map_1d
Purpose:create the 1d firing map of cells or output information regarding the fields in the firing maps
Arguments: resfile clufile whlfilelin smoothing_factor pix_per_bin_x [-c <filename>] [-i <filename>] [-x <num_of_x_bins_in_map][-t threshold_for_field][-p min_peak_field][-f][-b]
Compile:g++ -Wall -g -o firing_map_1d firing_map_1d.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:17.10.2009
***************************************************************/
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
  bool with_t_opt=false;
  bool with_f_opt=false;
  bool with_p_opt=false;
  bool with_b_opt=false;
  bool with_s_opt=false;
  bool with_r_opt=false;
  bool with_z_opt=false;
  bool with_k_opt=false;
  bool with_m_opt=false;
  bool with_n_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=5;
  int non_opt_arguments; // given by the user
  string cell_file_name; // list of cells
  string interval_file_name; // list of intervals
  int x_bins_opt;
  int percent_threshold_field =15; // percent of the peak firing rate
  double min_peak_field=5; // in Hz
  int min_bins_in_field=5; 
  int res_sampling_rate=20000; // in Hz
  int opt; // to get the option
  int correlation_type = 0;
  while ((opt=getopt(argc, argv, "nkr:zc:i:x:t:p:fb:s:m")) != -1)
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
	case 'x':
	  {
	    with_x_opt=true;
	    x_bins_opt=atoi(optarg);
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
	case 'k':
	  {
	    with_k_opt=true;
	    break;
	  }
	case 'p':
	  {
	    with_p_opt=true;
	    min_peak_field= atof(optarg);
	    break;
	  }
	case 'b':
	  {
	    with_b_opt=true;
	    min_bins_in_field=atoi(optarg);
	    break;
	  }
	case  's':
	  {
	    with_s_opt=true;
	    res_sampling_rate=atoi(optarg);
	    break;
	  }
	case 'r':
	  {
	    with_r_opt=true;
	    correlation_type=atoi(optarg);
	    break;
	  }
	case  'z':
	  {
	    with_z_opt=true;
	    break;
	  }
	case  'm':
	  {
	    with_m_opt=true;
	    break;
	  }
	case  'n':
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
      cerr << prog_name<< " resfile clufile whlfile smoothing_factor "
	   << "pixels_per_bin_x [-c <file_cell_list>] [-i <file_interval_list>] [-x <num_x_bins_in_map>] [-d <percentage_for_border_field>][-f]"
	   << "\n \n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu jc24-1404-0405.whl 3 8" << '\n';
      cerr << '\n';
      cerr <<"If you have option -c, then give the name of a file with list of cells\n";
      cerr <<"If you have option -i, then give the name of a file with a list of intervals\n";
      cerr <<"option -f, will output clu_of_field lower_boundary peak_bin higher_boudary peak_fr\n";
      cerr <<"option -p, to define the min peak friring for a field, default 5Hz\n";
      cerr <<"option -t, to define the threshold of a field as a percentage of the peak, default 10%\n";
      cerr <<"option -b, to define min_number_bins_in_field, default 10\n";
      cerr <<"option -s, then give the sampling rate of the res file\n";
      cerr <<"option -r, then print the correlation coefficient between all possible pairs of maps, arg 0: all bins not at -1, arg 1: all bins not -1 or not both at < 0.01\n";
      cerr <<"option -z, then print the time in overlapping fields for all possible pairs of maps\n";
      cerr <<"option -k, print the maximum firing rate in the map\n";
      cerr <<"option -m, print the information score, sparsity, max and std for each map\n";
      cerr <<"option -n, normalize the peak firing rate of each map to 1\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n";
      cerr <<"file_interval_list is a list of intervals, two intergers per line with a blank space in between\n"
	   <<"the spikes and occupency outside the time intervals are removed.";
      cerr << "output: cellno x y firingrate\n\n";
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
  res_file_name = argv[optind];
  clu_file_name = argv[optind+1];
  whl_file_name = argv[optind+2];
  sscanf(argv[optind+3], "%lf", &smoothing_factor);
  sscanf(argv[optind+4], "%d", &pixels_per_bin_x);
  if (smoothing_factor < 0)
    {
      cerr << prog_name << " smoothing factor needs to be >= 0\n";
      return(1);
    }
  if (pixels_per_bin_x < 1)
    {
      cerr << prog_name << " pixels_per_bin_x needs to be an integer larger than 0\n";
      return(1);
    }
  if (res_sampling_rate<=0)
    {
      cerr << prog_name << ": res_sampling_rate should be larger than 0\n";
      return(1);
    }
  
  // pointers to array for the data of the files
  int* res;
  int* clu;
  int* cells; // cell list
  double* x_whl;
  double* x_whl_cell;
  double* x_spike; // position of spikes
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
  double* one_place_field;
  double* all_place_fields;
  double* all_place_fields_copy;
  int target_cell; // clu no
  
  ///////// variables that set the size of the maps ///////////////
  /// variables are assigned a value after reading whl file ///////
  int num_bins_x; // number of bins in x dimension in each map
  int total_bins; // nummber of bins in one map
  int res_samples_per_whl_sample=512; // relative to res sampling
  double ms_per_sample = (double)res_samples_per_whl_sample/((double)res_sampling_rate/1000); 
  // 512 samples per frame, 20 samples per ms


  // variables for field detection
  double max_fr;
  double threshold_hz;
  int min_x_field;
  int max_x_field;
  int peak_location;
  double peak_field;
  int num_fields;
  double* low_field_limit;
  double* high_field_limit;
  double* peak_fr_field;
  double* field_peak_x;
  double zoomed_low_field_limit;
  double zoomed_high_field_limit;
  double zoomed_field_peak_x;
  int* clu_of_field;
  int max_x = 100; // for each cell is rescaled for map
  int num_bins_field = 25;
  int pixels_per_bin_field = max_x/num_bins_field;
  double* occ_map_field;
  double* all_fields;
  double* one_field;
  int bin_margin_in_field_detection=2;
  
   // variables for the correlation between peaks
  int num_pairs;
  int* p1;
  int* p2;
  double* map_p1;
  double* map_p2;
  double r;
  double overlap;
  double* valid_values_p1;
  double* valid_values_p2;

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
	  delete[] x_whl;
	  return 1;
	}
      cells = new  int[cell_lines];
      if(! read_one_column_file(prog_name, cell_file_name, cells, cell_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] x_whl;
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
	  delete[] x_whl;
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
	  delete[] start_interval;
	  delete[] end_interval;
	  return 1;
    }

 ///////////////////////////////////////////////////
 ////// calculate the size of the map //////////////
 ///////////////////////////////////////////////////
  map_size(x_whl,
	   whl_lines,
	   pixels_per_bin_x,
	   with_x_opt,
	   x_bins_opt,
	   num_bins_x, // to be assigned
	   total_bins); // to be assigend
  
  //////////////////////////////////////////////////////////
  ///          get the x and y position of every spikes  ///          
  //////////////////////////////////////////////////////////
  x_spike = new double[res_lines];
  spike_position(prog_name,
		 x_whl,
		 whl_lines,
		 res,
		 res_lines,
		 x_spike,
		 res_samples_per_whl_sample,
		 start_interval,
		 end_interval,
		 interval_lines);

  ///////////////////////////////////////////////////////////////////////////
  ///        get the occupency map                                       ////
  ///////////////////////////////////////////////////////////////////////////
  occ_map = new double[total_bins];
  occupency_histogram(num_bins_x,
		      pixels_per_bin_x,
		      x_whl,
		      whl_lines,
		      occ_map,
		      ms_per_sample,
		      start_interval,
		      end_interval,
		      interval_lines,
		      res_samples_per_whl_sample,
		      1);
  // smooth occupensy map
  smooth_double_gaussian(prog_name,occ_map, num_bins_x,smoothing_factor,-1.0);



  ///////////////////////////////////////////////////////////////////////////
  ///       get the place map for every cell         ////
  ///////////////////////////////////////////////////////////////////////////
  all_place_fields = new double[total_bins * cell_lines];
  for(int i = 0; i < cell_lines; i++)
    {     
      target_cell = cells[i];
      // use a pointer to place give the address for each cell
      one_place_field = all_place_fields + (i*total_bins);
      create_place_field_linear(num_bins_x,
				pixels_per_bin_x,
				x_spike, 
				clu,
				res_lines,
				target_cell,
				occ_map,
				one_place_field,
				1);
      /// smooth the place field
      smooth_double_gaussian(prog_name,
			     one_place_field, 
			     num_bins_x, 
			     smoothing_factor, 
			     -1.0);
      if (with_n_opt==true)
	{ // normalize the firing rate of each map to 1
	  normalize_max_to_1(prog_name,one_place_field,num_bins_x,-1.0);	  
	}
    }
  if (with_m_opt==true)
    {
      for(int i = 0; i < cell_lines ; i++)
	{     
	  target_cell = cells[i];
	  // use a pointer to place give the address for each cell
	  one_place_field = all_place_fields + (i*total_bins);
	  cout << target_cell 
	       << " " 
	       << information_score (prog_name,
				     target_cell,
				     res,
				     clu,
				     x_spike,
				     res_lines,
				     one_place_field,
				     occ_map,
				     total_bins) << " "
	       << sparsity_score (prog_name,
				  target_cell,
				  res,
				  clu,
				  x_spike,
				  res_lines,
				  one_place_field,
				  occ_map,
				  total_bins) << " "
	       << find_max(total_bins, one_place_field) << " " 
	       << standard_deviation(total_bins,one_place_field,-1.0)
	       << "\n";
	}
    }
  if (with_k_opt==true)
    {
      for (int i = 0; i < cell_lines;i++)
	{
	  target_cell = cells[i];
	  one_place_field = all_place_fields + (i*total_bins);
	  cout << target_cell << ' ' << find_max(total_bins,one_place_field) << '\n'; 
	}
    }
  if (with_m_opt==false&&with_k_opt==false&&with_f_opt==false&&with_r_opt==false&&with_z_opt==false) // print the maps
    {
      for(int i = 0; i < cell_lines; i++)
	{
	  target_cell = cells[i];
	  for(int x = 0; x < num_bins_x; x++)
	    {
	      cout << target_cell << ' '
		   << x << ' ' 
		   <<  all_place_fields[(x)+(num_bins_x*i)] << '\n'; 
	    }
	}
    }
  
  if (with_f_opt==true) // do the field detection for the map
    {
      // this is done in two steps for better detection
      // first the field is localised using the data from the entire maze
      // then a map of the field and the margin is done using 25 bins.
      // the precise limits of the fields are then calculated and printed
       // get the number of fields
      // step 1, detection of the fields using data from all maze
      bool dummy;
      all_place_fields_copy = new double[total_bins *cell_lines];
      for (int i = 0; i < total_bins*cell_lines;i++)
	{
	  all_place_fields_copy[i]=all_place_fields[i];
	}
      // get the number of fields
      num_fields=0;
      for(int i = 0; i < cell_lines; i++)
	{     
	  target_cell = cells[i];
	  // use a pointer to place give the address for each cell
	  one_place_field = all_place_fields_copy + (i*total_bins);
	  max_fr=find_max(total_bins,one_place_field);
	  while(max_fr>=min_peak_field)
	    {
	      cerr << ""; // on really rare occasion, not having that statement causes a segmentation fault, no clue what that means
	      // I hate black magic...
	      threshold_hz = max_fr*percent_threshold_field/100;
	      dummy=detect_one_field(one_place_field,
				     total_bins,
				     min_bins_in_field,
				     threshold_hz,
				     min_peak_field, // to set border of field to -1 if higher than possible peak
				     min_x_field,
				     max_x_field,
				     peak_location,
				     peak_field,
				     -1.0);
	      if (min_x_field != -1)
		{
		  num_fields++;
		}
	      max_fr=find_max(total_bins,one_place_field);
	    }
	}
      
      if (num_fields>0)
	{
	  // now allocate memory for the fields limit in whl_value
	  low_field_limit = new double[num_fields];
	  high_field_limit = new double[num_fields];
	  peak_fr_field = new double[num_fields]; 
	  clu_of_field = new int [num_fields];
	  field_peak_x = new double [num_fields];
	  x_whl_cell = new double [whl_lines];
	  occ_map_field = new double [num_bins_field];
	  all_fields = new double[num_fields*num_bins_field];
	  
	  for (int i = 0; i < total_bins*cell_lines;i++)
	    {
	      all_place_fields_copy[i]=all_place_fields[i];
	    }
	  // now do the detection again and save the limit of the fields
	  // get the number of fields
	  num_fields=0;
	  for(int i = 0; i < cell_lines; i++)
	    {    
	      target_cell = cells[i];
	      // use a pointer to place give the address for each cell
	      one_place_field = all_place_fields_copy + (i*total_bins);
	      max_fr=find_max(total_bins,one_place_field);
	      while(max_fr>=min_peak_field)
		{
		  cerr << ""; // on really rare occasion, not having that statement causes a segmentation fault, no clue what that means
		  // I hate black magic... I pay a beer to whoever can find why

		  threshold_hz = max_fr*percent_threshold_field/100;
		  dummy=detect_one_field(one_place_field,
					 total_bins,
					 min_bins_in_field,
					 threshold_hz,
					 min_peak_field, 
					 min_x_field,
					 max_x_field,
					 peak_location,
					 peak_field,
					 -1.0);
		  if (min_x_field != -1)
		    {
		      clu_of_field[num_fields]=cells[i];
		      // get the limit with a bin of margin so that we can look at the field with higher resolution
		      if (min_x_field> bin_margin_in_field_detection)
			{ 
			  low_field_limit[num_fields]= (min_x_field- bin_margin_in_field_detection)*pixels_per_bin_x; // put a margin of 1 bins
			}
		      else
			{ 
			  low_field_limit[num_fields]= 0;
			}
		      if ( max_x_field < total_bins- bin_margin_in_field_detection-1)
			{
			  high_field_limit[num_fields]=(max_x_field+ bin_margin_in_field_detection)*pixels_per_bin_x; // put a margin of 1 bins
			}
		      else
			{
			  high_field_limit[num_fields]=(total_bins-1)*pixels_per_bin_x;
			}
		      peak_fr_field[num_fields]=peak_field;
		      field_peak_x[num_fields]=(peak_location*pixels_per_bin_x)+pixels_per_bin_x/2; // mid of the bin
		      num_fields++;
		    }
		  max_fr=find_max(total_bins,one_place_field);
		}
	    }
	  // step 2, 
	  // now we have the limit of each field, make a histogram only with the data from the field
	  // and a small margin of  "bin_margin_in_field_detection" bins before and after when possible
	  for (int i = 0; i < num_fields; i++)
	    {
	      target_cell = clu_of_field[i];
	      one_field = all_fields + (i*num_bins_field);
	      // keep only field values and scale to 0-100
	      for (int j = 0; j < whl_lines; j++)
		{
		  if (x_whl[j]>low_field_limit[i]&&x_whl[j]<high_field_limit[i])
		    { x_whl_cell[j]=(x_whl[j]-low_field_limit[i])/(high_field_limit[i]-low_field_limit[i])*max_x;}
		  else
		    { x_whl_cell[j]=-1;}
		}
	      // reset the spike position, to the new whl file value
	      spike_position(prog_name,
			     x_whl_cell,
			     whl_lines,
			     res,
			     res_lines,
			     x_spike,
			     res_samples_per_whl_sample);
	      // make an occupency map in the field
	      occupency_histogram(num_bins_field, // num of bins x
				  pixels_per_bin_field,
				  x_whl_cell, 
				  whl_lines, // num lines in whl data
				  occ_map_field, // occupency map
				  ms_per_sample, // ms per sample for whl data
				  start_interval, // starts of the intervals in res value
				  end_interval, // ends of intervals in res value
				  interval_lines, // number of intervals
				  res_samples_per_whl_sample,
				  1); // because no repetition on the position axis
	      
	      // smooth occupensy map
	      smooth_double_gaussian(prog_name,occ_map_field, num_bins_field,3,-1.0);
	      
	      create_place_field_linear(num_bins_field,
					pixels_per_bin_field,
					x_spike, 
					clu,
					res_lines,
					target_cell,
					occ_map_field,
					one_field,
					1);
	      /// smooth the field
	      smooth_double_gaussian(prog_name,one_field, num_bins_field,3,-1.0);
	      
	      // now we have zoomed on the specific field and can set the limit of field precisely
	      get_limits_linear_field (num_bins_field,
				       one_field,
				       min_x_field,
				       peak_location,
				       max_x_field,
				       peak_field,
				       percent_threshold_field);
	      // adjust the limit of the field relative to the whl file
	      zoomed_low_field_limit=  low_field_limit[i]+
		((high_field_limit[i]-low_field_limit[i])/num_bins_field)*min_x_field;
	      zoomed_high_field_limit= low_field_limit[i]+
		((high_field_limit[i]-low_field_limit[i])/num_bins_field)*max_x_field;
	      zoomed_field_peak_x=     low_field_limit[i]+
		((high_field_limit[i]-low_field_limit[i])/num_bins_field)*peak_location;
	      
	      cout << clu_of_field[i] << " "
		   << zoomed_low_field_limit << " "
		   << zoomed_field_peak_x << " " 
		   << zoomed_high_field_limit << " " 
		   << peak_field << '\n';
	    }
	  delete[] low_field_limit;
	  delete[] high_field_limit;
	  delete[] peak_fr_field;
	  delete[] field_peak_x;
	  delete[] clu_of_field;
	  delete[] x_whl_cell;
	  delete[] occ_map_field;
	  delete[] all_fields;
	}
    }
  if (with_r_opt)
    {
      if (correlation_type==1)
	{// we need to modify the data so we will copy them first in a different array
	  valid_values_p1 = new double[total_bins];
	  valid_values_p2 = new double[total_bins];
	}
      // make pairs of cells
      num_pairs=num_possible_pairs(cell_lines);
      p1 = new int [num_pairs];
      p2 = new int [num_pairs];
      make_pairs(cell_lines,cells, p1, p2);
      // get the pointers to the cell maps
      for (int i = 0 ; i < num_pairs; i++)
	{
	  for (int j = 0; j < cell_lines; j++)
	    {
	      if (cells[j]==p1[i])
		{
		  map_p1=all_place_fields + (j*total_bins);
		}
	      if (cells[j]==p2[i])
		{
		  map_p2=all_place_fields + (j*total_bins);
		}
	    }
	  if (correlation_type==0)
	    { // do correlation excluding only bins at -1
	      r=correlation(prog_name, map_p1, map_p2, total_bins, -1);
	    }
	  if(correlation_type==1)
	    {// do correlation excluding bins with -1 and bins for which both cells are at 0
	      for (int j = 0; j < total_bins; j++)
		{
		  if (map_p1[j]<0.01&&map_p2[j]<0.01)
		    {
		      valid_values_p1[j]=-1;
		      valid_values_p2[j]=-1;
		    }
		  else
		    {
		      valid_values_p1[j]=map_p1[j];
		      valid_values_p2[j]=map_p2[j];
		    }
		}
	      r=correlation(prog_name, valid_values_p1, valid_values_p2, total_bins, -1);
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
		  map_p1=all_place_fields + (j*total_bins);
		}
	      if (cells[j]==p2[i])
		{
		  map_p2=all_place_fields + (j*total_bins);
		}
	    }
	  overlap=time_field_overlap(prog_name, map_p1, map_p2, occ_map, total_bins, min_peak_field, percent_threshold_field);
	  cout << p1[i] << " " << p2[i] << " " << overlap << '\n';
	}
      delete[] p1;
      delete[] p2;
    }

  delete[] res;
  delete[] clu;
  delete[] x_whl;
  delete[] occ_map;
  delete[] x_spike;
  delete[] all_place_fields;
  delete[] cells;
  delete[] start_interval;
  delete[] end_interval;
  return 0;
}
