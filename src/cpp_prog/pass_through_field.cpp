/**************************************************************
pass_through_field
Purpose:
- print map of the detected fields [-f]
- print the entry and exit intervals for each run through the fileds [-r]
- print phase histo of spike while the animal is in one field [-h]

       
Arguments: resfile clufile whlfile smoothing_factor pix_per_bin_x pix_per_bin_y [-c <filename>] [-i <filename>] [-x <num_of_x_bins_in_map] [-y <num_of_y_bins_in_map] [-t threshold_for_field][-p min_peak_field][-f][-b][-d][-h][-r][-z]
Compile:g++ -Wall -g -o pass_through_field pass_through_field.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:11.09.2008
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
  bool with_y_opt=false;
  bool with_t_opt=false;
  bool with_f_opt=false;
  bool with_p_opt=false;
  bool with_b_opt=false;
  bool with_d_opt=false;
  bool with_s_opt=false;
  bool with_w_opt=false;
  bool with_h_opt=false;
  bool with_r_opt=false;
  bool with_z_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=6;
  int non_opt_arguments; // given by the user
  string cell_file_name; // list of cells
  string interval_file_name; // list of intervals
  string cycle_file_name;
  int x_bins_opt;
  int y_bins_opt;
  int percent_threshold_field =10; // percent of the peak firing rate
  int min_peak_field=5; // in Hz
  int min_bins_in_field=10; 
  int res_sampling_rate=20000; // in Hz
  int res_samples_per_whl_sample=512; // relative to res sampling
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "zrh:s:w:c:i:x:y:t:p:fb:d")) != -1)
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
	    with_s_opt=true;
	    res_sampling_rate=atoi(optarg);
	    break;
	  }
	case  'w':
	  {
	    with_w_opt=true;
	    res_samples_per_whl_sample=atoi(optarg);
	    break;
	  }
	case 'i':
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
	  }
	case 'h':
	  {
	    with_h_opt=true;
	    cycle_file_name=optarg;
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
	case 'r':
	  {
	    with_r_opt=true;
	    break;
	  }
	case 'p':
	  {
	    with_p_opt=true;
	    min_peak_field= atoi(optarg);
	    break;
	  }
	case 'b':
	  {
	    with_b_opt=true;
	    min_bins_in_field=atoi(optarg);
	    break;
	  }
	case 'd':
	  {
	    with_d_opt=true;
	    break;
	  }
	case 'z': // properties of passes
	  {
	    with_z_opt=true;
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
      cerr <<"option -p, to define the min peak friring for a field, default 5Hz\n";
      cerr <<"option -t, to define the threshold of a field as a percentage of the peak, default 10%\n";
      cerr <<"option -b, to define min_number_bins_in_field, default 10\n";
      cerr <<"option -f, will output the map for each field\n";
      cerr <<"option -r, will output the runs through each field\n";
      cerr <<"option -h, will output the phase histogram of the spikes that are in the field\n";
      cerr <<"option -z, will output properties of passes through the fields\n";
      cerr <<"option -d, print the clu map after field detection\n";
      cerr <<"option -s, then give the sampling rate of the res file\n";
      cerr <<"option -w, then give the number of res samples per whl sample\n";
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
  int smoothing_factor;
  int pixels_per_bin_x;
  int pixels_per_bin_y;
  res_file_name = argv[optind];
  clu_file_name = argv[optind+1];
  whl_file_name = argv[optind+2];
  sscanf(argv[optind+3], "%d", &smoothing_factor);
  sscanf(argv[optind+4], "%d", &pixels_per_bin_x);
  sscanf(argv[optind+5], "%d", &pixels_per_bin_y);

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


  // pointers to array for the data of the files
  int* res;
  int* clu;
  int* clu_2;
  int* res_2;
  int* cells; // cell list
  double* x_whl;
  double* y_whl;
  double* x_spike; // position of spikes
  double* y_spike;
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int* start_interval_index;
  int* end_interval_index;
  int num_cells; // from the clu file
  // to know how many lines there are in each file
  int res_lines = 0;
  int clu_lines = 0;
  int whl_lines = 0;
  int cell_lines = 0;
  int interval_lines = 0;
  int cycle_lines = 0;

  // pointers to arrays to store the different maps
  double* occ_map;
  double* one_place_map; // one per clu
  double* all_place_maps;
  double* all_place_maps_without_fields;

  double* one_place_field; // one per detected field
  double* all_place_fields;
  int num_fields;
  int* clu_of_field;
  int target_cell; // clu no
  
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

  // for the phase of spikes
  int* cycle_1;
  int* cycle_2;
  int* cycle_3;
  int* cycle_4;
  int* cycle_5;
  int cycle_file_num_columns;

  int* all_entry;
  int* all_exit;
  int* one_entry;
  int* one_exit;
  int* num_passes;
  int max_passes = 0;
  double* all_fr;
  double* fr;
  int* all_time_elapsed_previous_run;
  int* time_elapsed_previous_run;
  int min_pass_duration_ms=500; // min time in field to be considered a pass
  int min_pass_exit_time_ms=500; // min time outside field to be considered outside
  
  int num_cell_int;
  int* cell_start_int;
  int* cell_end_int;
  int* cell_start_int_index;
  int* cell_end_int_index;
  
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

  // get the index in the res file for the beginning and end of interval
  start_interval_index = new int[interval_lines];
  end_interval_index = new int[interval_lines];
  if(!res_index_for_intervals(prog_name, 
			      interval_lines,
			      start_interval,
			      end_interval, 
			      res_lines, 
			      res,
			      start_interval_index,
			      end_interval_index))
    {
      cerr << prog_name << ": problem with function res_index_for_intervals\n";
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] x_whl;
      delete[] y_whl;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      return 1;
    }
  ///////////////////////////////////////////////////
  //// if phase data read from file             /////
  ////////////////////////////////////////////////////
  if (with_h_opt)
    {
      if(! file_length(prog_name,cycle_file_name, cycle_lines))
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
      if (! file_num_columns(prog_name,cycle_file_name,cycle_file_num_columns))
	{   
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] x_whl;
	  delete[] y_whl;
	  delete[] start_interval;
	  delete[] end_interval;
	}
      if (cycle_file_num_columns!=2&& cycle_file_num_columns!=5)
	{
	  cerr << prog_name << " need cycle files with 2 or 5 columns, not " << cycle_file_num_columns << '\n';
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] x_whl;
	  delete[] y_whl;
	  delete[] start_interval;
	  delete[] end_interval;
	  return 1;
	}
      if (cycle_file_num_columns==2)
	{
	  // get the data in the array whl_data
	  cycle_1 = new int[cycle_lines];
	  cycle_5 = new int[cycle_lines];
	  if(! read_two_columns_file(prog_name, cycle_file_name, cycle_1, cycle_5, cycle_lines))
	    {
	      delete[] res;
	      delete[] clu;
	      delete[] cells;
	      delete[] x_whl;
	      delete[] y_whl;
	      delete[] start_interval;
	      delete[] end_interval;
	      delete[] cycle_1;
	      delete[] cycle_5;
	      return 1;
	    }
	  // make sure the intervals are sorted chronologically
	  if(! check_interval_chronology(prog_name,cycle_lines,cycle_1,cycle_5))
	    {
	      cerr << prog_name << ": problem with chronology of the intervals\n"
		   << "consider using sort to sort your intervals \n";
	      delete[] res;
	      delete[] clu;
	      delete[] cells;
	      delete[] x_whl;
	      delete[] y_whl;
	      delete[] start_interval;
	      delete[] end_interval;
	      delete[] cycle_1;
	      delete[] cycle_5;
	      return 1;
	    }
	}
      if (cycle_file_num_columns==5)
	{
	  // get the data in the array whl_data
	  cycle_1 = new int[cycle_lines];
	  cycle_2 = new int[cycle_lines];
	  cycle_3 = new int[cycle_lines];
	  cycle_4 = new int[cycle_lines];
	  cycle_5 = new int[cycle_lines];
	  if(! read_five_columns_file(prog_name, cycle_file_name, cycle_1, cycle_2, cycle_3, cycle_4,cycle_5, cycle_lines))
	    {
	      delete[] res;
	      delete[] clu;
	      delete[] cells;
	      delete[] x_whl;
	      delete[] y_whl;
	      delete[] start_interval;
	      delete[] end_interval;
	      delete[] cycle_1;
	      delete[] cycle_2;
	      delete[] cycle_3;
	      delete[] cycle_4;
	      delete[] cycle_5;
	      return 1;
	    }
	  // make sure the intervals are sorted chronologically
	  if(!check_interval_chronology(prog_name,cycle_lines,cycle_1,cycle_2,cycle_3,cycle_4,cycle_5))
	    {
	      cerr << prog_name << ": problem with chronology of the cycles\n"
		   << "consider using sort to sort your cycles \n";
	      delete[] res;
	      delete[] clu;
	      delete[] cells;
	      delete[] x_whl;
	      delete[] y_whl;
	      delete[] start_interval;
	      delete[] end_interval;
	      delete[] cycle_1;
	      delete[] cycle_2;
	      delete[] cycle_3;
	      delete[] cycle_4;
	      delete[] cycle_5;
	      return 1;
	    }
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
    
  
  /////////////////////////////////////////////////////
  //// assigned the memory to make the firing maps ////
  /////////////////////////////////////////////////////
  x_spike = new double[res_lines];
  y_spike = new double[res_lines];
  occ_map = new double[total_bins];
  all_place_maps = new double[total_bins * num_cells]; // is that the right maps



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
			   all_place_maps, // is taht the right map???
			   ms_per_sample,
			   res_samples_per_whl_sample,
			   smoothing_factor);
    

  ////////////////////////////////////////////////////////////////////////////
  ////      detect all the fields for our list of cells                   ////
  ////////////////////////////////////////////////////////////////////////////
  num_fields=0;
  
  all_place_maps_without_fields = new double [total_bins*num_cells]; // copy of maps which will be changed by detection
  // copy the field into an array that will be modified during field detection 
  for (int i = 0; i < total_bins*num_cells; i++)
    {
      all_place_maps_without_fields[i]=all_place_maps[i];
    }
  // find the number of detected fields
  for(int i = 0; i < cell_lines; i++)
    {
      target_cell = cells[i];
      // use a pointer to place give the address for each cell
      one_place_map = all_place_maps_without_fields + (i*total_bins);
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
	      num_fields++;
	    }
	  max_fr=find_max(total_bins,one_place_map);
	}
    }
  
  ///////////////////////////////////
  // create a map for each field  ///
  ///////////////////////////////////
  all_place_fields = new double[total_bins * num_fields];
  clu_of_field = new int [num_fields];
  for (int i = 0; i < total_bins*num_cells; i++)
    {
      all_place_maps_without_fields[i]=all_place_maps[i];
    }
  // loop and get a map of each field
  num_fields=0;
  for(int i = 0; i < cell_lines; i++)
    {
      target_cell = cells[i];
      // use a pointer to place give the address for each cell
      one_place_map = all_place_maps_without_fields + (i*total_bins);
      max_fr=find_max(total_bins,one_place_map);
      while(max_fr>=min_peak_field)
	{
	  one_place_field = all_place_fields +(num_fields*total_bins);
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
			   -1.0,
			   one_place_field);
	  if (mean_x_field != -1)
	    {
	      clu_of_field[num_fields]=target_cell;
	      num_fields++;
	    }
	  max_fr=find_max(total_bins,one_place_map);
	}
    }
  ///////////////////////////////////////////////////////////
  ////////// get the entry and exit times for each field ////
  ///////////////////////////////////////////////////////////
  // first find the max number of passes across fields
  max_passes=0;
  num_passes = new int [num_fields];
  for(int i = 0; i < num_fields; i++)
    {
      one_place_field = all_place_fields + (i*total_bins);
      num_passes[i]=num_passes_in_field(one_place_field,
					num_bins_x,
					num_bins_y,
					pixels_per_bin_x,
					pixels_per_bin_y,
					x_whl,
					y_whl,
					whl_lines,
					res_sampling_rate,
					res_samples_per_whl_sample,
					min_pass_duration_ms,
					min_pass_exit_time_ms,
					-1);
    }
  max_passes=find_max(num_fields,num_passes);
  all_entry = new int[max_passes*num_fields];
  all_exit = new int[max_passes*num_fields];
  all_fr = new double[max_passes*num_fields];
  all_time_elapsed_previous_run = new int [max_passes*num_fields];
  cerr << "max " << max_passes << " num_fields " << num_fields << '\n'; 
  for(int i = 0; i < num_fields; i++)
    {
      one_place_field = all_place_fields + (i*total_bins);
      fr=all_fr+(i*max_passes);
      time_elapsed_previous_run=all_time_elapsed_previous_run + (i*max_passes);
      one_entry=all_entry+(i*max_passes);
      one_exit=all_exit+(i*max_passes);
      // get the time for each pass
      pass_in_field_entry_exit_time(one_place_field,
				    num_bins_x,
				    num_bins_y,
				    pixels_per_bin_x,
				    pixels_per_bin_y,
				    x_whl,
				    y_whl,
				    whl_lines,
				    one_entry,
				    one_exit,
				    res_sampling_rate,
				    res_samples_per_whl_sample,
				    min_pass_duration_ms,
				    min_pass_exit_time_ms,
				    -1);
      // get the time between the passes
      for (int j = 0; j < num_passes[i];j++)
	{
	  if (j==0)
	    {
	      time_elapsed_previous_run[j]=-1;
	    }
	  else
	    {
	      time_elapsed_previous_run[j]=one_entry[j]-one_exit[j-1];
	    }
	}
      // get the mean fr during each pass
      for (int j = 0; j < num_passes[i];j++)
	{
	  fr[j]=get_firing_rate(prog_name,
				clu_of_field[i],
				res,
				clu,
				res_lines,
				one_entry[j],
				one_exit[j],
				res_sampling_rate);
	}
    }
  
  ////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////
  ////////// do different things depending on options ////
  ////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////
  
  // output properties of passes through the field
  if (with_z_opt)
    {
      for(int i = 0; i < num_fields; i++)
	{
	  
	  one_entry=all_entry+(i*max_passes);
	  one_exit=all_exit+(i*max_passes);
	  fr=all_fr+(i*max_passes);
	  time_elapsed_previous_run=all_time_elapsed_previous_run + (i*max_passes);
	  for(int j = 0; j < num_passes[i]; j++)
	    {
	      cout << clu_of_field[i] << "_" << i << " " << j << " " 
		   << one_entry[j] << " "
		   << one_exit[j] << " "
		   << one_entry[j]/(double)res_sampling_rate << " " 
		   << one_exit[j]/(double)res_sampling_rate << " " 
		   << one_exit[j]/(double)res_sampling_rate -
		one_entry[j]/(double)res_sampling_rate << " " ;
	      if (j==0)
		{ cout << -1 << " ";}
	      else
		{ cout << time_elapsed_previous_run[j]/(double)res_sampling_rate << " ";}
	      cout << fr[j] << '\n';
	    }
	}
    }
  // output the map for each field
  if (with_f_opt)
    {
      for(int i = 0; i < num_fields; i++)
	{
	  one_place_field = all_place_fields + (i*total_bins);
	  for(int x = 0; x < num_bins_x; x++)
	    {
	      for(int y = 0; y < num_bins_y; y++)
		{
		  cout << clu_of_field[i] << "_" << i << ' '
		       << x << ' ' 
		       << y << ' '
		       << one_place_field[x*num_bins_y + y] << '\n'; 
		}
	    }
	}
    }
  // print the intervals for all the runs through the fields
  if (with_r_opt)
    {
      for(int i = 0; i < num_fields; i++)
	{ 
	  one_entry=all_entry+(i*max_passes);
	  one_exit=all_exit+(i*max_passes);
	  for (int j = 0; j < num_passes[i]; j++)
	    {
	      cout << clu_of_field[i] << "_" << i << ' ' 
		   << one_entry[j] << " " << one_exit[j] << '\n';
	    }
	}
    }
  // print the phase histogram for spikes in each field
  if(with_h_opt)
    {
      cerr << "total number of fields " << num_fields << '\n';
      // variables for histogram
      int deg_per_cycle=360; // degree per cycle
      int bins_per_histo=36; // in total
      int num_repetitions=2;
      double* histo;
      histo = new double[bins_per_histo];
      clu_2= new int [res_lines];
      res_2= new int [res_lines];
      for(int i = 0; i < num_fields; i++)
	{
	  
	  // make a clu file with only the target cell in it
	  for (int j = 0; j < res_lines;j++)
	    { 
	      res_2[j]=res[j];
	      if (clu[j]==clu_of_field[i])
		{
		  clu_2[j]=1;
		}
	      else
		{
		  clu_2[j]=0;
		}
	    }
	  one_entry=all_entry+(i*max_passes);
	  one_exit=all_exit+(i*max_passes);
	  num_cell_int=num_intervals_after_joining_AND(prog_name,
						       one_entry,
						       one_exit,
						       num_passes[i],
						       start_interval,
						       end_interval,
						       interval_lines);
	  cell_start_int = new int [num_cell_int];
	  cell_end_int = new int [num_cell_int];
	  cell_start_int_index = new int [num_cell_int];
	  cell_end_int_index = new int [num_cell_int];
	  
	 
	  join_two_lists_of_intervals_AND(prog_name,
					  one_entry,
					  one_exit,
					  num_passes[i],
					  start_interval,
					  end_interval,
					  interval_lines,
					  cell_start_int,
					  cell_end_int);
	  // find the res index of these intervals
	  res_index_for_intervals(prog_name, 
				  num_cell_int,
				  cell_start_int,
				  cell_end_int, 
				  res_lines, 
				  res_2,
				  cell_start_int_index,
				  cell_end_int_index);
	  
	  // set the res value outside intervals to -1
	  set_res_outside_interval_to_minus_one(num_cell_int,
						cell_start_int_index,
						cell_end_int_index,
						res_lines,
						res_2);
	  if (cycle_file_num_columns==2)
	    {
	      make_phase_histograms_all_cells_probability(prog_name,
							  res_2,
							  clu_2,
							  res_lines,
							  cycle_1,
							  cycle_5,
							  cycle_lines,
							  histo,
							  bins_per_histo,
							  1, //num cells
							  bins_per_histo,
							  deg_per_cycle,
							  num_repetitions,
							  cell_start_int,
							  cell_end_int,
							  num_cell_int);
	    }
	  if (cycle_file_num_columns==5)
	    {
	      make_phase_histograms_all_cells_probability(prog_name,
							  res_2,
							  clu_2,
							  res_lines,
							  cycle_1,
							  cycle_2,
							  cycle_3,
							  cycle_4,
							  cycle_5,
							  cycle_lines,
							  histo,
							  bins_per_histo,
							  1, //num cells
							  bins_per_histo,
							  deg_per_cycle,
							  num_repetitions,
							  cell_start_int,
							  cell_end_int,
							  num_cell_int);
	    }
	  smooth_double_gaussian(prog_name,
				 histo,
				 bins_per_histo,
				 smoothing_factor,
				 -1);
	  for (int j = 0; j < bins_per_histo; j++)
	    {
	      cout << clu_of_field[i] << "_" << i << ' ' 
		   << deg_per_cycle/bins_per_histo*num_repetitions*j << " " 
		   << histo[j] << '\n';
	    }
	  delete[] cell_start_int;
	  delete[] cell_end_int;
	  delete[] cell_start_int_index;
	  delete[] cell_end_int_index;
	}
      delete[] res_2;
      delete[] clu_2;
      delete[] histo;
    }

  delete[] res;
  delete[] clu;
  delete[] x_whl;
  delete[] y_whl;
  delete[] occ_map;
  delete[] x_spike;
  delete[] y_spike;
  delete[] all_place_maps;
  delete[] all_place_fields;
  delete[] cells;
  delete[] start_interval;
  delete[] end_interval;
  delete[] all_place_maps_without_fields;
  delete[] clu_of_field;
  delete[] num_passes;
  delete[] all_entry;
  delete[] all_exit;
  delete[] all_fr;
  delete[] all_time_elapsed_previous_run;
  if (with_h_opt)
    {
      if (cycle_file_num_columns==2)
	{
	  
	  delete[] cycle_1;
	  delete[] cycle_5;
	}
      if (cycle_file_num_columns==5)
	{ 
	  delete[] cycle_1;
	  delete[] cycle_2;
	  delete[] cycle_3;
	  delete[] cycle_4;
	  delete[] cycle_5;
	}
    }
  return 0;
}
