/**************************************************************
Copyright (C) 2010 Kevin Allen
grid_properties

Purpose: 
Do the spatial analysis of grid cells. First the program make the spatial autocorrelation map.
You can get the results using the -a option. 

All the subsequent analysis depend on the correct detection of the 6 fields around the center 
of the spatial autocorrelation map. A field is a number of adjacent pixels that have a value above
a threshold. The variables used in that detection of the fields are given as the 6th and 
7th arguments to the program. Arg 6 is is the minimum number of adjacent pixels that a field
 must have to be considered a field. The arg 7 is a threshold for a pixel to be considered 
in a field (should be between 0 and 1, around .1 is ok). You can check the results of the
detection of the fields by using the option -d. 

Once you are happy with the detection of the 6 fields around the center of the spatial 
autocorrelation map, you can call the program with the same arg 6 and 7 and ask for properties of 
the grid pattern.

To get the position and size of the 6 peaks, use option -p
The output with p option : cell_no x y area_field_pixels radius distance_from_mid_map

To get the mean spacing between the 6 peaks and the center, use option -s
The output with s option : cell_no spacing

To get the orientation of the grid pattern [east = 0 deg, north = 90 deg], use option -o
The output with o option : cell_no orientation

To get the gridness score, the program must first detect the 6 fields around the center of the
map and keep only the value in the map for these 6 fiels. To see that, use the option -z

To get the gridness score, use the option -g

To get the correlation as the map is rotated, use the option -h

To print all the maps created during the rotation, use option -k


Summary of the different options
    1) -a :print the spatial autocorrelation
    2) -d :print the spatial autocorrelation without the detected fields (to test detection)
    3) -p :print the position of the 6 detected peak center closer to center
    4) -s :print the mean spacing between center of map and the 6 closest fields
    5) -o :print the orientation of the grid
    6) -z :print the autocorrelation maps that are used for the gridness score
    7) -g :print the gridness score (mean r at 60 and 120) - (mean r at 30,90,150)
    8) -h :print the r value when rotating the autocorrelation map (including only the ring of the 6 closest fields)
    9) -k :print all the rotated maps that were used in the calculation of -h
Arguments: resfile clufiel whlfile smoothing_factor pix_per_bin min_num_bins_per_field field_threshold
           [-c <filename>] [-i <filename>]  [-x <num_of_x_bins_in_map] [-y <num_of_y_bins_in_map]
           [-a][-d][-s][-o][-g][-r][-f][-p][-z][-h][-k][-w]
Compile: g++ -Wall -g -o grid_properties grid_properties.cpp ../../lib/libelectro.a

To package : 



Author:Kevin Allen
Date:25.04.2009
****************************************************************/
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
  bool with_c_opt=false;
  bool with_i_opt=false;
  bool with_x_opt=false;
  bool with_y_opt=false;
  bool with_d_opt=false;
  bool with_s_opt=false;
  bool with_o_opt=false;
  bool with_a_opt=false;
  bool with_p_opt=false;
  bool with_g_opt=false;
  bool with_z_opt=false;
  bool with_h_opt=false;
  bool with_k_opt=false;
  bool with_S_opt=false;
  bool with_P_opt=false;
  bool with_e_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=7;
  int non_opt_arguments; // given by the user
  string cell_file_name; // list of cells
  string interval_file_name; // list of intervals
  int x_bins_opt=-1; // will be overwritten if used
  int y_bins_opt=-1;
  int rotation_degrees=2;
  int number_fields_to_detect=40;
  int number_shufflings=100;
  int min_shift_ms=20000; // 20 sec shift minimum
  int res_samples_per_whl_sample=512; 
  int res_sampling_rate=20000; // in hz
  double px_per_cm=1.0; // to print spacing in cm
  srand((unsigned)time(0)); // for the shuffling
  int opt; // to get the option

  
  while ((opt=getopt(argc, argv, "c:i:x:y:kzdhsogapr:f:S:w:R:P:e")) != -1)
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
	case 'y':
	  {
	    with_y_opt=true;
	    y_bins_opt=atoi(optarg);
	    break;
	  }
	case 'd':
	  {
	    with_d_opt=true;
	    break;
	  }
	case 'a':
	  {
	    with_a_opt=true;
	    break;
	  }
	case 's':
	  {
	    with_s_opt=true;
	    break;
	  }
	case 'o':
	  {
	    with_o_opt=true;
	    break;
	  }
	case 'p':
	  {
	    with_p_opt=true;
	    break;
	  }
	case 'r':
	  {
	    rotation_degrees=atoi(optarg);
	    break;
	  }
	case 'f':
	  {
	    number_fields_to_detect=atoi(optarg);
	    break;
	  }
	case 'g':
	  {
	    with_g_opt=true;
	    break;
	  }
	case 'z':
	  {
	    with_z_opt=true;
	    break;
	  }
	case 'h':
	  {
	    with_h_opt=true;
	    break;
	  }
	case 'k':
	  {
	    with_k_opt=true;
	    break;
	  }
	case 'S':
	  {
	    with_S_opt=true;
	    number_shufflings=atoi(optarg);
	    break;
	  }
	case 'w':
	  {
	    res_samples_per_whl_sample=atoi(optarg);
	    break;
	  }
	case 'R':
	  {
	    res_sampling_rate=atoi(optarg);
	    break;
	  }
	case 'P':
	  {
	    with_P_opt=true;
	    px_per_cm=atof(optarg);
	    break;
	  }
	case 'e':
	  {
	    with_e_opt=true;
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
      cerr <<"Usage for " << prog_name << "is \n"
	   <<"progname resfile clufile whlfile smoothing_factor pix_per_bin min_bins_per_field field_threshold\n"
	   <<"[-c <cell_file_name>] [-i <interval_file_name>][-x <num_of_x_bins_in_map>][-y <num_of_y_bins_in_map>][-a][-d][-s][-o][-g][-r <degree_per_rotation>][-f <num_fields_to_detect>]\n\n"
	   <<"Here is an example: "
	   << prog_name << " jc24-1404-0405.res.1 jc24-1404-0405.clu.1 jc24-1404-0405.whl_sel 3 10 50 .1 -a\n" ;
      cerr <<"option -c, then give the name of a file with list of cells\n";
      cerr <<"option -i, then give the name of a file with a list of intervals\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n";
      cerr <<"file_interval_list is a list of intervals, two intergers per line with a blank space in between\n"
	   <<"the spikes and occupancy outside the time intervals are removed.\n";
      cerr <<"option -a, print the spatial autocorrelation\n";
      cerr <<"option -d, print the spatial autocorrelation without detected fields\n";
      cerr <<"option -p, print the location of 6 detected peaks closer to the center of autocorrelation map\n"
	   <<"option -s, print the spacing of the grid\n"
	   <<"option -o, print the orientation of the grid\n"
	   <<"option -z, print the map use for gridness score\n"
	   <<"option -g, print the gridness score\n"
	   <<"option -h, print the r values when rotating the spatial autocorrelation map\n"
	   <<"option -k, print all the maps that are used if you give option -h (rotated maps)\n"
	   <<"option -e, print the ellipse tilt direction, eccentricity of the 6 fields surrounding the center of the autocorrelation\n"
	   <<"option -r, then give the number of degree for each step in the calculation of gridness\n"
	   <<"option -S, will print grid scores after shifting the spikes on the animal's path, " << number_shufflings << " times\n"
	   <<"option -f, then give the total number of fields to detect in autocorrelation (should be higher than 7)\n"
	   <<"option -w, then give the res_samples_per_whl_sample, default = 512\n"
	   <<"option -R, then give the res sampling rate, default = 20000\n"
	   <<"option -P, then give pixels per cm and the output of -s (spacing) will be in cm\n";

      
      cerr << "you gave:\n";	   
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  string res_file_name;
  string clu_file_name;
  string whl_file_name;
  double smoothing_factor;
  int pixels_per_bin;
  int min_num_bins_per_field; // for a region of high value considered a field
  float field_threshold; // for a pixel to be considered high 

  res_file_name = argv[optind];
  clu_file_name = argv[optind+1];
  whl_file_name = argv[optind+2];
  sscanf(argv[optind+3], "%lf", &smoothing_factor);
  sscanf(argv[optind+4], "%d", &pixels_per_bin);
  sscanf(argv[optind+5], "%d", &min_num_bins_per_field);
  sscanf(argv[optind+6], "%f", &field_threshold);
  
  if (smoothing_factor < 0)
    {
      cerr << prog_name << ": smoothing factor should be higher than 0\n";
      cerr << "it was :" << smoothing_factor << '\n';
      return 1;
    }
  if (pixels_per_bin < 1)
    {
      cerr << prog_name << ": pixels_per_bin should be 1 or above \n";
      cerr << "it was :" << pixels_per_bin << '\n';
      return 1;
    }
  if (min_num_bins_per_field < 1)
    {
      cerr << prog_name << ": min_num_bins_per_field should be above 0\n";
      cerr << "it was :" << min_num_bins_per_field << '\n';
      return 1;
    }
  if (field_threshold < 0 || field_threshold > 1)
    {
      cerr << prog_name << ": field threshold should be between 0 and 1\n";
      cerr << "it was :" << field_threshold << '\n';
      return 1;
    }
  if(res_sampling_rate < 10 || res_sampling_rate > 48000)
    {
      cerr << prog_name << ": res_sampling_rate should be between 10 and 48000\n";
      cerr << "it was :" << res_sampling_rate << '\n';
      return 1;
    }

  if(res_samples_per_whl_sample < 10 || res_samples_per_whl_sample > 1000)
    {
      cerr << prog_name << ": res_samples_per_whl_sample should be between 10 and 1000\n";
      cerr << "it was :" << res_samples_per_whl_sample << '\n';
      return 1;
    }
  
  if(px_per_cm<=0)
    {
      cerr << prog_name << ": px_per_cm is smaller or equal to 0\n";
      cerr << "it was :" << px_per_cm << '\n';
      return 1;
    }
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
  double* one_place_field;
  double* all_place_fields;
  int target_cell; // clu no
  
  ///////// variables that set the size of the maps ///////////////
  /// variables are assigned a value after reading whl file ///////
  int num_bins_x; // number of bins in x dimension in each map
  int num_bins_y; // 
  int total_bins; // nummber of bins in one map


  double ms_per_sample = (double)res_samples_per_whl_sample/((double)res_sampling_rate/1000); 
  // 512 samples per frame, 20 samples per ms
  double* one_auto_map;
  double* all_auto_map;
  // for spatial autocorrelation maps
  int auto_num_bins_x; // +1 is in case of residual
  int auto_num_bins_y; // if someone change the setup
  int auto_total_bins;
  int min_bins_for_autocorrelation = 20;


  double* a = NULL;
  double* b = NULL;
  double* ellipse_tilt_direction = NULL;
  double* ellipticity = NULL;
  double* eccentricity = NULL;

  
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

  // trick to make the firing maps and autocorrelations smaller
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
  map_size(x_whl,
	   y_whl,
	   whl_lines,
	   pixels_per_bin,
	   pixels_per_bin,
	   with_x_opt,
	   with_y_opt,
	   x_bins_opt,
	   y_bins_opt,
	   num_bins_x, // to be assigned
	   num_bins_y, // to be assigned
	   total_bins); // to be assigend

  auto_num_bins_x = (num_bins_x*2)+1; 
  auto_num_bins_y = (num_bins_y*2)+1; // if someone change the setup
  auto_total_bins = auto_num_bins_x * auto_num_bins_y;
  

  ////////////////////////////////////////////////////////
  /// assigned memory for the place firing maps        ///
  ////////////////////////////////////////////////////////
  x_spike = new double[res_lines];
  y_spike = new double[res_lines];
  occ_map = new double[total_bins];
  all_place_fields = new double[total_bins * num_cells];
  //////////////////////////////////////////////////////
  //// make the place firing map of each cell     //////
  //////////////////////////////////////////////////////
  create_place_firing_maps(prog_name,
			   num_bins_x,
			   num_bins_y, 
			   pixels_per_bin,
			   pixels_per_bin,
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
			   all_place_fields,
			   ms_per_sample,
			   res_samples_per_whl_sample,
			   smoothing_factor);
  
  ///////////////////////////////////////////////////////////////////////////////////////////
  ///                 create the spatial autocorrelation maps   ////
  //////////////////////////////////////////////////////////////////////////////////////////
  all_auto_map = new double[auto_total_bins * num_cells];
  for(int i = 0; i < cell_lines; i++)
    {       
      // use a pointer to place give the address for each cell
      one_auto_map = all_auto_map + (i*auto_total_bins);
      // use a pointer to place give the address for each cell
      one_place_field = all_place_fields + (i*total_bins);
      // make the spatial autocorrelation map
      create_spatial_autocorrelation_map(prog_name,
					 one_place_field, 
					 one_auto_map,
					 num_bins_x,
					 num_bins_y,
					 auto_num_bins_x,
					 auto_num_bins_y,
					 min_bins_for_autocorrelation);
    }

  ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  //// the autocorrelation is done so now do analysis depending on options ///
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
  /// print the spatial autocorrelation
  if(with_a_opt==true)
    {
       for(int i = 0; i < cell_lines; i++)
	{       
	  // use a pointer to place give the address for each cell
	  one_auto_map = all_auto_map + (i*auto_total_bins);
	  for(int x = 0; x < auto_num_bins_x; x++)
	    {
	      for(int y = 0; y < auto_num_bins_y; y++)
		{
		  cout << cells[i] << ' '
		       << x << ' ' 
		       << y << ' ' 
		       <<  one_auto_map[((x*auto_num_bins_y) + y)] << '\n'; 
		}
	    }
	}
    }

  /// print the autocorrelation map with the detected fields set to -2
  /// and the mean of each peak set to 1 (red dot)
  if(with_d_opt==true)
    {
      for(int i = 0; i < cell_lines; i++)
	{       
	  one_auto_map = all_auto_map + (i*auto_total_bins);
	  detect_and_remove_field(prog_name,
				  one_auto_map,
				  auto_num_bins_x,
				  auto_num_bins_y,
				  number_fields_to_detect, // min number of bins in fields
				  min_num_bins_per_field,
				  field_threshold, // threshold for field
				  -2); // invalid
	  for(int x = 0; x < auto_num_bins_x; x++)
	    {
	      for(int y = 0; y < auto_num_bins_y; y++)
		{
		  cout << cells[i] << ' '
		       << x << ' ' 
		       << y << ' ' 
		       <<  one_auto_map[((x*auto_num_bins_y) + y)] << '\n'; 
		}
	    }
	}
    }

  
  if(with_p_opt==true)
    {
      double * x_field_res;
      double * y_field_res;
      double * radius_field_res;
      double * distance_to_mid_res;
      int  * area_field_res;
      int num_fields_in_res = 7;
      
      x_field_res = new double [num_fields_in_res];
      y_field_res = new double [num_fields_in_res];
      radius_field_res = new double [num_fields_in_res];
      distance_to_mid_res = new double [num_fields_in_res];
      area_field_res = new int [num_fields_in_res];
      for(int i = 0; i < cell_lines; i++)
	{       
	  // use a pointer to place give the address for each cell
	  one_auto_map = all_auto_map + (i*auto_total_bins);
	  grid_closest_peaks_to_middle(prog_name,
				       one_auto_map,
				       auto_num_bins_x,
				       auto_num_bins_y,
				       pixels_per_bin,
				       number_fields_to_detect,
				       min_num_bins_per_field,
				       field_threshold, 
				       -2.,
				       x_field_res, // res for results
				       y_field_res,
				       radius_field_res,
				       distance_to_mid_res,
				       area_field_res,
				       num_fields_in_res);
	  // print the properties of the six fields around the 
	  for (int j = 1; j < num_fields_in_res; j++)
	    {
	      cout << cells[i] << " " 
		   << x_field_res[j]-(auto_num_bins_x/2*pixels_per_bin) << " "  // relative to center 0,0
		   << y_field_res[j]-(auto_num_bins_x/2*pixels_per_bin) << " "  // relative to center 0,0
		   << area_field_res[j] << " " 
		   << radius_field_res[j] << " " 
		   << distance_to_mid_res[j] << "\n";
	    }
	}

      delete[] x_field_res;
      delete[] y_field_res;
      delete[] radius_field_res;
      delete[] distance_to_mid_res;
      delete[] area_field_res;
    }

  // print the mean spacing between the centrer of autocorrelation map and the 
  // 6 closest detected fields around it
  if(with_s_opt==true)
    {
      for(int i = 0; i < cell_lines; i++)
	{       
	  one_auto_map = all_auto_map + (i*auto_total_bins);
	  cout << cells[i] << " ";
	  if(with_P_opt)
	    {
	      // cm
	      cout << grid_spacing(prog_name,
				   one_auto_map,
				   auto_num_bins_x,
				   auto_num_bins_y,
				   pixels_per_bin,
				   number_fields_to_detect, // min number of bins in fields
				   min_num_bins_per_field,
				   field_threshold, // threshold for field
				   -2.)/px_per_cm;
	    }
	  else
	    {
	      // pixels
	      cout << grid_spacing(prog_name,
				   one_auto_map,
				   auto_num_bins_x,
				   auto_num_bins_y,
				   pixels_per_bin,
				   number_fields_to_detect, // min number of bins in fields
				   min_num_bins_per_field,
				   field_threshold, // threshold for field
				   -2.);
	    }
	  cout << '\n'; // invalid
	    
	}
    }

  if(with_e_opt==true)
    { // print ellipse tilt direction, ellipticity and eccentricity
      
      a = new double[cell_lines];
      b = new double[cell_lines];
      ellipse_tilt_direction = new double [cell_lines];
      ellipticity = new double [cell_lines];
      eccentricity = new double [cell_lines];

      for(int i = 0; i < cell_lines; i++)
	{       
	  one_auto_map = all_auto_map + (i*auto_total_bins);
	  
	  grid_ellipse(prog_name,
		       one_auto_map,
		       auto_num_bins_x,
		       auto_num_bins_y,
		       pixels_per_bin,
		       number_fields_to_detect, // min number of bins in fields
		       min_num_bins_per_field,
		       field_threshold, // threshold for field
		       -2.0,
		       a[i],
		       b[i], 
		       ellipse_tilt_direction[i], 
		       ellipticity[i], 
		       eccentricity[i]);
	  
	  cout << cells[i] << " "
	       << a[i] << " "
	       << b[i] << " " 
	       << ellipse_tilt_direction[i]/(2*M_PI)*360 << " "
	       << ellipticity[i] << " "
	       << eccentricity[i] << '\n';
	}
    }

  




  // print the orientation of the grid pattern relative to east
  // east = 0 north = 90 west = 180 south =270;
  if(with_o_opt==true)
    {
      for(int i = 0; i < cell_lines; i++)
	{       
	  // use a pointer to place give the address for each cell
	  one_auto_map = all_auto_map + (i*auto_total_bins);
	  cout << cells[i] << " " << grid_orientation(prog_name,
						      one_auto_map,
						      auto_num_bins_x,
						      auto_num_bins_y,
						      pixels_per_bin,
						      number_fields_to_detect, // min number of bins in fields
						      min_num_bins_per_field,
						      field_threshold, // threshold for field
						      -2.) // invalid
	       << '\n'; 
	}
    }

  if(with_z_opt==true)
    {
      for(int i = 0; i < cell_lines; i++)
	{       
	  // print the r value when rotating the autocorrelation map
	  one_auto_map = all_auto_map + (i*auto_total_bins);
	  target_cell = cells[i];
	  print_map_for_gridness(prog_name,
				 target_cell,
				 one_auto_map,
				 auto_num_bins_x,
				 auto_num_bins_y,
				 pixels_per_bin,
				 number_fields_to_detect,
				 min_num_bins_per_field,
				 field_threshold, 
				 -2.);
	}
    }
  if(with_h_opt==true)
    {
      for(int i = 0; i < cell_lines; i++)
	{       
	  // print the r value when rotating the autocorrelation map
	  one_auto_map = all_auto_map + (i*auto_total_bins);
	  target_cell = cells[i];
	  grid_correlation_rotation(prog_name,
				    target_cell,
				    one_auto_map,
				    auto_num_bins_x,
				    auto_num_bins_y,
				    pixels_per_bin,
				    number_fields_to_detect,
				    min_num_bins_per_field,
				    field_threshold, 
				    rotation_degrees,
				    -2.);
	}
    }

 if(with_k_opt==true)
    {
     
      for(int i = 0; i < cell_lines; i++)
	{       
	  // print the r value when rotating the autocorrelation map
	  one_auto_map = all_auto_map + (i*auto_total_bins);
	  target_cell = cells[i];
	  print_rotated_maps_for_correlation(prog_name,
					     target_cell,
					     one_auto_map,
					     auto_num_bins_x,
					     auto_num_bins_y,
					     pixels_per_bin,
					     number_fields_to_detect,
					     min_num_bins_per_field,
					     field_threshold, 
					     rotation_degrees,
					     -2.);
	}
    }
 if(with_g_opt==true)
   {
     for(int i = 0; i < cell_lines; i++)
       {       
	 // print the grid score
	 one_auto_map = all_auto_map + (i*auto_total_bins);
	 cout << cells[i] << " " << gridness_score(prog_name,
						   one_auto_map,
						   auto_num_bins_x,
						   auto_num_bins_y,
						   pixels_per_bin,
						   number_fields_to_detect,
						   min_num_bins_per_field,
						   field_threshold, 
						   rotation_degrees,
						   -2.) << '\n';
       }
   }
 
 if (with_S_opt==true)
   {
     int* ori_res;
     int* ori_clu;
     ori_res=new int [res_lines];
     ori_clu=new int[res_lines];
     // so that we can shift the spikes from the original res and clu files
     for (int i = 0; i < res_lines; i++)
       {
	 ori_res[i]=res[i];
	 ori_clu[i]=clu[i];
       }
     // print the grid score of cells after shifting the spikes on the path of the animal
     for(int shift = 0; shift < number_shufflings;shift++)
       {
	 for (int i = 0; i < res_lines; i++)
	   { // if that is not done, the min_shift_ms will not work properly
	     res[i]=ori_res[i];
	     clu[i]=ori_clu[i];
	   }
	 shift_spike_train(res, clu,res_lines, res_sampling_rate,min_shift_ms);
	 create_place_firing_maps(prog_name,
				  num_bins_x,
				  num_bins_y, 
				  pixels_per_bin,
				  pixels_per_bin,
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
				  all_place_fields,
				  ms_per_sample,
				  res_samples_per_whl_sample,
				  smoothing_factor);
	 for(int i = 0; i < cell_lines; i++)
	   {
	     // use a pointer to place give the address for each cell
	     one_auto_map = all_auto_map + (i*auto_total_bins);
	     // use a pointer to place give the address for each cell
	     one_place_field = all_place_fields + (i*total_bins);
	     // make the spatial autocorrelation map
	     create_spatial_autocorrelation_map(prog_name,
						one_place_field, 
						one_auto_map,
						num_bins_x,
						num_bins_y,
						auto_num_bins_x,
						auto_num_bins_y,
						min_bins_for_autocorrelation);
	     cout << cells[i] << " " << gridness_score(prog_name,
						       one_auto_map,
						       auto_num_bins_x,
						       auto_num_bins_y,
						       pixels_per_bin,
						       number_fields_to_detect,
						       min_num_bins_per_field,
						       field_threshold, 
						       rotation_degrees,
						       -2.) << '\n';
	   }
       }
     delete[] ori_res;
     delete[] ori_clu;
   }

 if(with_e_opt)
   {
     delete[] a;
     delete[] b;
     delete[] ellipse_tilt_direction;
     delete[] ellipticity;
     delete[] eccentricity;
   }


 delete[] res;
 delete[] clu;
 delete[] x_whl;
 delete[] y_whl;
 delete[] occ_map;
 delete[] x_spike;
 delete[] y_spike;
 delete[] all_place_fields;
 delete[] cells;
 delete[] start_interval;
 delete[] end_interval;
 delete[] all_auto_map;
 return 0;  
}
