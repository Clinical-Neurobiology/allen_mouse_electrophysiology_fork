/**************************************************************
Copyright (C) 2013 Kevin Allen
compare_1d_field_within
Purpose:compare firing fields in two conditions using a within field design, makes 3 maps: 1) detection map, 2)condition 1 map 3) condition 2 map 
Author:Kevin Allen
Date:05.09.2013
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
  bool with_x_opt=false;
  bool with_m_opt=false;
  bool with_f_opt=false;
  bool with_l_opt=false;
  bool with_P_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=8;
  int non_opt_arguments; // given by the user
  string cell_file_name; // list of cells
  string interval_file_name; // list of intervals
  int x_bins_opt=0;
  int percent_threshold_field =15; // percent of the peak firing rate
  double min_peak_field=5; // in Hz
  int min_bins_in_field=5; 
  int res_sampling_rate=20000; // in Hz
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "c:x:t:p:b:s:mflP")) != -1)
    {
      switch (opt)
	{
	case  'c':
	  {
	    with_c_opt=true;
	    cell_file_name=optarg;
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
	    percent_threshold_field = atoi(optarg);
	    break;
	  }
	case 'p':
	  {
	    min_peak_field= atof(optarg);
	    break;
	  }
	case 'b':
	  {
	    min_bins_in_field=atoi(optarg);
	    break;
	  }
	case  's':
	  {
	    res_sampling_rate=atoi(optarg);
	    break;
	  }
	case  'm':
	  {
	    with_m_opt=true;
	    break;
	  }
	case  'f':
	  {
	    with_f_opt=true;
	    break;
	  }
	case  'l':
	  {
	    with_l_opt=true;
	    break;
	  }
	case  'P':
	  {
	    with_P_opt=true;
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
      cerr << prog_name<< " resfile clufile whlfile smoothing_factor pixels_per_bin intervals_detect intervals_condition_one intervals_condition_two"
	   << " [-c <file_cell_list>] [-x <num_x_bins_in_map>] [-t <field_threshold_percent>] [-p <min_field_peak_hz>] [ -b <min_bins_in_field>] [-s <sampling_rate>] [-m]"
	   << "\n \n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu jc24-1404-0405.whl 1.5 12 int1 int2 int3" << '\n';
      cerr << '\n';
      cerr <<"option -c, then give the name of a file with list of cells\n";
      cerr <<"option -p, to define the min peak friring for a field, default 5Hz\n";
      cerr <<"option -t, to define the threshold of a field as a percentage of the peak, default 10%\n";
      cerr <<"option -b, to define min_number_bins_in_field, default 10\n";
      cerr <<"option -s, then give the sampling rate of the res file\n";
      cerr <<"option -m, will print the calculated map\n";
      cerr <<"option -f, will detect the firing fields using the detection intervals\n";
      cerr <<"option -l, will print the beginning, peak location, end and peak rate of detected fields\n";
      cerr <<"option -P, will print the detected fields in the 3 conditions\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n";
      cerr <<"file_interval_list is a list of intervals, two intergers per line with a blank space in between\n"
	   <<"the spikes and occupancy outside the time intervals are removed.";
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
  double pixels_per_bin_x;
  string d_interval_file_name;
  string c1_interval_file_name;
  string c2_interval_file_name;
  res_file_name = argv[optind];
  clu_file_name = argv[optind+1];
  whl_file_name = argv[optind+2];
  sscanf(argv[optind+3], "%lf", &smoothing_factor);
  sscanf(argv[optind+4], "%lf", &pixels_per_bin_x);
  d_interval_file_name = argv[optind+5];
  c1_interval_file_name = argv[optind+6];
  c2_interval_file_name = argv[optind+7];
  if (smoothing_factor < 0)
    {
      cerr << prog_name << " smoothing factor needs to be >= 0\n";
      return(1);
    }
  if (pixels_per_bin_x <= 0 )
    {
      cerr << prog_name << " pixels_per_bin_x needs to be a double larger than 0\n";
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
  double* d_x_spike; // position of spikes
  double* c1_x_spike; // position of spikes
  double* c2_x_spike; // position of spikes
  int* d_start_interval; // store the values from the interval file
  int* d_end_interval;
  int* c1_start_interval; // store the values from the interval file
  int* c1_end_interval;
  int* c2_start_interval; // store the values from the interval file
  int* c2_end_interval;
  int num_cells; // from the clu file
  // to know how many lines there are in each file
  int res_lines = 0;
  int clu_lines = 0;
  int whl_lines = 0;
  int cell_lines = 0;
  int d_lines = 0;
  int c1_lines = 0;
  int c2_lines = 0;
  
  // pointers to arrays to store the different maps
  double* d_occ_map;
  double* d_one_place_map;
  double* d_all_place_maps;
  double* d_all_place_maps_copy;
  double* c1_occ_map;
  double* c1_one_place_map;
  double* c1_all_place_maps;
  double* c2_occ_map;
  double* c2_one_place_map;
  double* c2_all_place_maps;

  int target_cell; // clu no
  
  ///////// variables that set the size of the maps ///////////////
  /// variables are assigned a value after reading whl file ///////
  int num_bins_x; // number of bins in x dimension in each map
  int total_bins; // number of bins in one map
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
  int num_fields=0;
  double* low_field_limit;
  double* high_field_limit;
  double* peak_fr_field;
  double* field_peak_x;
  int* clu_of_field;
  int max_x = 100; // for each cell is rescaled for map
  int num_bins_field = 20;

  double* occ_map_field;
  double* d_all_fields;
  double* d_one_field;
  double* c1_all_fields;
  double* c1_one_field;
  double* c2_all_fields;
  double* c2_one_field;


  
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

  ////////////////////////////////////////////////////////////////
  ////// read the detection interval file  ///////
  ////////////////////////////////////////////////////////////////
  if(! file_length(prog_name,d_interval_file_name, d_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] x_whl;
      return 1;
    }
  // get the data in the array res_data
  d_start_interval = new  int[d_lines];
  d_end_interval = new int [d_lines];
  if(! read_two_columns_file(prog_name, d_interval_file_name, d_start_interval, d_end_interval, d_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] x_whl;
      delete[] cells;
      delete[] d_start_interval;
      delete[] d_end_interval;
      return 1;
    }
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,d_lines,d_start_interval,d_end_interval))
    {
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] x_whl;
      delete[] d_start_interval;
      delete[] d_end_interval;
      return 1;
    }

  //////////////////////////////////////////////////////////////////
  //// read condition 1 interval file ///////////////
  /////////////////////////////////////////////////////////////////
  if(! file_length(prog_name,c1_interval_file_name, c1_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] x_whl;
      delete[] d_start_interval;
      delete[] d_end_interval;
      return 1;
    }
  // get the data in the array res_data
  c1_start_interval = new  int[c1_lines];
  c1_end_interval = new int [c1_lines];
  if(! read_two_columns_file(prog_name, c1_interval_file_name, c1_start_interval, c1_end_interval, c1_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] x_whl;
      delete[] cells;
      delete[] d_start_interval;
      delete[] d_end_interval;
      delete[] c1_start_interval;
      delete[] c1_end_interval;
      return 1;
    }
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,c1_lines,c1_start_interval,c1_end_interval))
    {
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] x_whl;
      delete[] d_start_interval;
      delete[] d_end_interval;
      delete[] c1_start_interval;
      delete[] c1_end_interval;
      return 1;
    }

  //////////////////////////////////////////////////////////////////
  //// read condition 2 interval file ///////////////
  /////////////////////////////////////////////////////////////////
  if(! file_length(prog_name,c2_interval_file_name, c2_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] x_whl;
      delete[] d_start_interval;
      delete[] d_end_interval;
      delete[] c1_start_interval;
      delete[] c1_end_interval;
      return 1;
    }
  // get the data in the array res_data
  c2_start_interval = new  int[c2_lines];
  c2_end_interval = new int [c2_lines];
  if(! read_two_columns_file(prog_name, c2_interval_file_name, c2_start_interval, c2_end_interval, c2_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] x_whl;
      delete[] cells;
      delete[] d_start_interval;
      delete[] d_end_interval;
      delete[] c1_start_interval;
      delete[] c1_end_interval;
      delete[] c2_start_interval;
      delete[] c2_end_interval;
      return 1;
    }
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,c2_lines,c2_start_interval,c2_end_interval))
    {
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] x_whl;
      delete[] d_start_interval;
      delete[] d_end_interval;
      delete[] c1_start_interval;
      delete[] c1_end_interval;
      delete[] c2_start_interval;
      delete[] c2_end_interval;
      return 1;
    }

  /////////////////////////////////////////////////////////////////
  /// calculate the size of the map //////////////
  /////////////////////////////////////////////////////////////////
  map_size(x_whl,
	   whl_lines,
	   pixels_per_bin_x,
	   with_x_opt,
	   x_bins_opt,
	   num_bins_x, // to be assigned
	   total_bins); // to be assigend
  
  /////////////////////////////////////////////////////////////////////////////////
  ///          get the x and y position of every spikes  ///          
  ////////////////////////////////////////////////////////////////////////////////
  d_x_spike = new double[res_lines];
  c1_x_spike = new double[res_lines];
  c2_x_spike = new double[res_lines];
  spike_position(prog_name,
		 x_whl,
		 whl_lines,
		 res,
		 res_lines,
		 d_x_spike,
		 res_samples_per_whl_sample,
		 d_start_interval,
		 d_end_interval,
		 d_lines);
  spike_position(prog_name,
		 x_whl,
		 whl_lines,
		 res,
		 res_lines,
		 c1_x_spike,
		 res_samples_per_whl_sample,
		 c1_start_interval,
		 c1_end_interval,
		 c1_lines);
  spike_position(prog_name,
		 x_whl,
		 whl_lines,
		 res,
		 res_lines,
		 c2_x_spike,
		 res_samples_per_whl_sample,
		 c2_start_interval,
		 c2_end_interval,
		 c2_lines);

  ///////////////////////////////////////////////////////////////////////////
  ///        get the occupancy map                      ////
  ///////////////////////////////////////////////////////////////////////////
  d_occ_map = new double[total_bins];
  c1_occ_map = new double[total_bins];
  c2_occ_map = new double[total_bins];
  occupancy_histogram(num_bins_x,
		      pixels_per_bin_x,
		      x_whl,
		      whl_lines,
		      d_occ_map,
		      ms_per_sample,
		      d_start_interval,
		      d_end_interval,
		      d_lines,
		      res_samples_per_whl_sample,
		      1);
  occupancy_histogram(num_bins_x,
		      pixels_per_bin_x,
		      x_whl,
		      whl_lines,
		      c1_occ_map,
		      ms_per_sample,
		      c1_start_interval,
		      c1_end_interval,
		      c1_lines,
		      res_samples_per_whl_sample,
		      1);
  occupancy_histogram(num_bins_x,
		      pixels_per_bin_x,
		      x_whl,
		      whl_lines,
		      c2_occ_map,
		      ms_per_sample,
		      c2_start_interval,
		      c2_end_interval,
		      c2_lines,
		      res_samples_per_whl_sample,
		      1);
  // smooth occupansy map
  smooth_double_gaussian(prog_name,d_occ_map, num_bins_x,smoothing_factor,-1.0);
  smooth_double_gaussian(prog_name,c1_occ_map, num_bins_x,smoothing_factor,-1.0);
  smooth_double_gaussian(prog_name,c2_occ_map, num_bins_x,smoothing_factor,-1.0);

  ///////////////////////////////////////////////////////////////////////////
  ///       get the place map for every cell         ////
  //////////////////////////////////////////////////////////////////////////
  d_all_place_maps = new double[total_bins * cell_lines];
  c1_all_place_maps = new double[total_bins * cell_lines];
  c2_all_place_maps = new double[total_bins * cell_lines];
  for(int i = 0; i < cell_lines; i++)
    {     
      target_cell = cells[i];
      // use a pointer to place give the address for each cell
      d_one_place_map = d_all_place_maps + (i*total_bins);
      c1_one_place_map = c1_all_place_maps + (i*total_bins);
      c2_one_place_map = c2_all_place_maps + (i*total_bins);

      create_place_field_linear(num_bins_x, pixels_per_bin_x, 
				d_x_spike, 
				clu, res_lines, target_cell,
				d_occ_map,
				d_one_place_map,
				1);
      create_place_field_linear(num_bins_x, pixels_per_bin_x, 
				c1_x_spike, 
				clu, res_lines, target_cell,
				c1_occ_map,
				c1_one_place_map,
				1);
      create_place_field_linear(num_bins_x, pixels_per_bin_x, 
				c2_x_spike, 
				clu, res_lines, target_cell,
				c2_occ_map,
				c2_one_place_map,
				1);
      
      /// smooth the place field
      smooth_double_gaussian(prog_name,d_one_place_map, num_bins_x, smoothing_factor, -1.0);
      smooth_double_gaussian(prog_name,c1_one_place_map, num_bins_x, smoothing_factor, -1.0);
      smooth_double_gaussian(prog_name,c2_one_place_map, num_bins_x, smoothing_factor, -1.0);
    }
  
  if (with_m_opt) // print the firing maps of the 3 conditions
    {
      for(int i = 0; i < cell_lines; i++)
  	{
	  target_cell = cells[i];
	  d_one_place_map = d_all_place_maps + (i*total_bins);
	  c1_one_place_map = c1_all_place_maps + (i*total_bins);
	  c2_one_place_map = c2_all_place_maps + (i*total_bins);
	  for(int x = 0; x < num_bins_x; x++)
	    {
	      cout << target_cell << "_d "
		   << x << ' ' 
		   <<  d_one_place_map[x] << '\n'; 
	    }
	  for(int x = 0; x < num_bins_x; x++)
	    {
	      cout << target_cell << "_c1 "
		   << x << ' ' 
		   <<  c1_one_place_map[x] << '\n'; 
	    }
	  for(int x = 0; x < num_bins_x; x++)
	    {
	      cout << target_cell << "_c2 "
		   << x << ' ' 
		   <<  c2_one_place_map[x] << '\n'; 
	    }
 	}
    }
  

 if (with_f_opt==true) // do the field detection for the detection maps
   {
     // this is done in two steps for better detection
     // first the field is localised using the data from the entire maze
     // then a map of the field and the margin is done using 25 bins.
     // the precise limits of the fields are then calculated and printed
     // get the number of fields
     // step 1, detection of the fields using data from all maze
     // get the number of fields
     for(int i = 0; i < cell_lines; i++)
       {
	 d_one_place_map = d_all_place_maps + (i*total_bins);
	 num_fields=get_number_fields_1d(prog_name,d_one_place_map,total_bins, min_bins_in_field,percent_threshold_field,min_peak_field);
	 if (num_fields>0)
	   {
       	     // now allocate memory for the fields limit in whl_value
 	     low_field_limit = new double[num_fields];
       	     high_field_limit = new double[num_fields];
       	     peak_fr_field = new double[num_fields]; 
       	     field_peak_x = new double [num_fields];
	     
	     get_data_fields_1d(prog_name,
				d_one_place_map,
				total_bins,
				min_bins_in_field,
				percent_threshold_field,
				min_peak_field,
				low_field_limit,
				high_field_limit,
				peak_fr_field,
				field_peak_x,
				num_fields,
				x_whl,
				whl_lines,
				pixels_per_bin_x,
				res,clu,res_lines,cells[i],
				res_samples_per_whl_sample,
				ms_per_sample,
				d_start_interval,
				d_end_interval,
				d_lines);
	     
	     if(with_l_opt)
	       {// print information about detected fields
		 for(int j = 0; j < num_fields; j++)
		   {
		     cout << cells[i] << " " 
			  << low_field_limit[j] << " " 
			  << field_peak_x[j] << " " 
			  << high_field_limit[j] << " " 
			  << peak_fr_field[j] << "\n"; 
		   }
	       }

	     if(with_P_opt) // print detected fields in the 3 conditions
	       {
		 d_all_fields = new double [num_bins_field*num_fields];
		 c1_all_fields = new double [num_bins_field*num_fields];
		 c2_all_fields = new double [num_bins_field*num_fields];
		 		 
		 for(int j = 0; j < num_fields; j++)
		   {
		     d_one_field=d_all_fields+(j*num_bins_field);
		     c1_one_field=c1_all_fields+(j*num_bins_field);
		     c2_one_field=c2_all_fields+(j*num_bins_field);

		     make_field_firing_map_1d(prog_name,
					      low_field_limit[j],
					      high_field_limit[j],
					      x_whl,
					      whl_lines,
					      d_one_field,num_bins_field,
					      res,clu,res_lines,cells[i],
					      res_samples_per_whl_sample, ms_per_sample,
					      d_start_interval, d_end_interval, d_lines);
		     make_field_firing_map_1d(prog_name,
					      low_field_limit[j],
					      high_field_limit[j],
					      x_whl,
					      whl_lines,
					      c1_one_field,num_bins_field,
					      res,clu,res_lines,cells[i],
					      res_samples_per_whl_sample, ms_per_sample,
					      c1_start_interval, c1_end_interval, c1_lines);
		     make_field_firing_map_1d(prog_name,
					      low_field_limit[j],
					      high_field_limit[j],
					      x_whl,
					      whl_lines,
					      c2_one_field,num_bins_field,
					      res,clu,res_lines,cells[i],
					      res_samples_per_whl_sample, ms_per_sample,
					      c2_start_interval, c2_end_interval, c2_lines);

		     


		     for(int k =0; k < num_bins_field; k++)
		       {
			 cout << cells[i] << "_d_"<< j << " "  << k << " " << d_one_field[k] << "\n";
		       }
		     for(int k =0; k < num_bins_field; k++)
		       {
			 cout << cells[i] << "_c1_" << j << " "  << k << " " << c1_one_field[k] << "\n";
		       }
		     for(int k =0; k < num_bins_field; k++)
		       {
			 cout << cells[i] << "_c2_" << j << " " << k << " " << c2_one_field[k] << "\n";
		       }
		     
		   }
		 delete[] d_all_fields;
		 delete[] c1_all_fields;
		 delete[] c2_all_fields;
	       }
	     
	     delete[] low_field_limit;
	     delete[] high_field_limit;
	     delete[] peak_fr_field;
	     delete[] field_peak_x;
	   }
       }
   }
       // 	     for (int i = 0; i < total_bins*cell_lines;i++)
       // 	       {
       // 		 d_all_place_maps_copy[i]=d_all_place_maps[i];
       // 	       }
	 
     


  // if (with_m_opt==true)
  //   {
  //     for(int i = 0; i < cell_lines ; i++)
  // 	{     
  // 	  target_cell = cells[i];
  // 	  // use a pointer to place give the address for each cell
  // 	  one_place_field = all_place_fields + (i*total_bins);
  // 	  cout << target_cell 
  // 	       << " " 
  // 	       << information_score (prog_name,
  // 				     one_place_field,
  // 				     occ_map,
  // 				     total_bins) << " "
  // 	       << sparsity_score (prog_name,
  // 				  one_place_field,
  // 				  occ_map,
  // 				  total_bins) << " "
  // 	       << find_max(total_bins, one_place_field) << " " 
  // 	       << standard_deviation(total_bins,one_place_field,-1.0)
  // 	       << "\n";
  // 	}
  //   }

  // if (with_k_opt==true)
  //   {
  //     for (int i = 0; i < cell_lines;i++)
  // 	{
  // 	  target_cell = cells[i];
  // 	  one_place_field = all_place_fields + (i*total_bins);
  // 	  cout << target_cell << ' ' << find_max(total_bins,one_place_field) << '\n'; 
  // 	}
  //   }
  // if (with_m_opt==false&&with_k_opt==false&&with_f_opt==false&&with_r_opt==false&&with_z_opt==false) // print the maps
  //   {
  //     for(int i = 0; i < cell_lines; i++)
  // 	{
  // 	  target_cell = cells[i];
  // 	  for(int x = 0; x < num_bins_x; x++)
  // 	    {
  // 	      cout << target_cell << ' '
  // 		   << x << ' ' 
  // 		   <<  all_place_fields[(x)+(num_bins_x*i)] << '\n'; 
  // 	    }
  // 	}
  //   }
  

  delete[] res;
  delete[] clu;
  delete[] cells;
  delete[] x_whl;
  delete[] d_start_interval;
  delete[] d_end_interval;
  delete[] c1_start_interval;
  delete[] c1_end_interval;
  delete[] c2_start_interval;
  delete[] c2_end_interval;
  delete[] d_x_spike;
  delete[] c1_x_spike;
  delete[] c2_x_spike;
  delete[] d_occ_map;
  delete[] c1_occ_map;
  delete[] c2_occ_map;
  delete[] d_all_place_maps;
  delete[] c1_all_place_maps;
  delete[] c2_all_place_maps;
  return 0;
}
