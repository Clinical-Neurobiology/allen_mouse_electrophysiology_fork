/**************************************************************
Copyright (C) 2010 Kevin Allen
head_direction
Purpose:get the head direction tuning curve for cells
Arguments:resfile clufile whlhd smoothing_factor deg_per_bins [-c <cell_list>] [-i <intervals>] [-s <sampling_rate>][-r <num_repetitions>] [-w <res_samples_per_whd_samples][-v]
Output:cellno deg firing_rate
Compile: g++ -Wall -g -o head_direction head_direction.cpp ../../lib/libelectro.a
Author:Kevin Allen
Date:10-09-08
***************************************************************/
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <unistd.h> // gnu c library
#include <assert.h>
#include <math.h>
#include "libelectro.h"
#include "../../config.h"
using namespace std;
//////////////////////////////////////////////////////////////
/////////////////////////main function ///////////////////////
//////////////////////////////////////////////////////////////
int main(int argc, char *argv[])
{
  string prog_name=argv[0];
  // flags for options
  bool with_c_opt= false;
  bool with_i_opt=false;
  bool with_s_opt=false;
  bool with_r_opt=false;
  bool with_w_opt=false;
  bool with_v_opt=false;
  bool with_S_opt=false;
  bool with_h_opt=false;
  // variables necessary to get the option argument
  int num_arg_needed=5;
  int non_opt_arguments; // given by the user
  string cell_file_name; // list of cells
  string interval_file_name; // list of intervals
  int res_sampling_rate=20000; // in Hz
  int res_samples_per_whl_sample=512; // relative to res sampling
  int num_repetitions=2;
  int number_shufflings=100;
  srand((unsigned)time(0)); // for the shuffling
  int min_shift_ms=20000; // 20 sec shift minimum
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "c:i:s:r:w:vSh")) != -1)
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
	case 's':
	  {
	    with_s_opt=true;
	    res_sampling_rate=atoi(optarg);
	    break;
	  }
	case 'w':
	  {
	    with_w_opt=true;
	    res_samples_per_whl_sample=atoi(optarg);
	    break;
	  }
	case 'v':
	  {
	    with_v_opt=true;
	    break;
	  }
	case 'r':
	  {
	    with_r_opt=true;
	    num_repetitions=atoi(optarg);
	    break;
	  }
	case 'S':
	  {
	    with_S_opt=true;
	    break;
	  }
	case 'h':
	  {
	    with_h_opt=true;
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
      cerr << prog_name<< " resfile clufile head_dir_whl smoothing_factor deg_per_bins "
	   << "[-c <file_cell_list>] [-i <file_interval_list>] [-s <res_sampling_rate>][-r <num_repetitions_of_histogram>][-v][-w <num_res_samples_per_whd_samples>]"
	   << "\n \n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu jc24-1404-0405.whd 3 10" << '\n';
      cerr << '\n';
      cerr <<"Option -c, then give the name of a file with list of cells\n";
      cerr <<"Option -i, then give the name of a file with a list of intervals\n";
      cerr <<"Option -s, then give the res sampling in Hz, default 20000\n";
      cerr <<"Option -w, then give the res samples per whd sample, default 512\n";
      cerr <<"Option -r, then give the number of repetions of output, default 2\n";
      cerr <<"Option -v, will output clu num_spikes mean_direction mean_vector_length rayleigh_p peak_rate\n";
      cerr <<"Option -S, will do shuffling and output clu num_spikes mean_direction mean_vector_length rayleigh_p peak_rate\n";
      cerr <<"Option -h, will print clu time hd of the spikes of each cell\n";
      cerr <<"head_dir_whl file should contain the head direction of the animal, one or three columns (last column will be used";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n";
      cerr <<"file_interval_list is a list of intervals, two intergers per line with a blank space in between\n"
	   <<"the spikes and occupancy outside the time intervals are removed.\n";
      cerr <<"with -S, run the program on individual trial (e.g., ka1724-01012015_01.res ka1724-01012015_01.clu ka1724-01012015_01.whd). Don't use -i\n";
      cerr << "output: cellno deg firingrate\n\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
	return (1);
    }
  // variables for the arguments and options
  string res_file_name;
  string clu_file_name;
  string whl_file_name;
  int smoothing_factor;
  int degrees_per_bin; // should be changed to deg_per_bin
  res_file_name = argv[optind];
  clu_file_name = argv[optind+1];
  whl_file_name = argv[optind+2];
  sscanf(argv[optind+3], "%d", &smoothing_factor);
  sscanf(argv[optind+4], "%d", &degrees_per_bin);


  // pointers to arrays for the data
  double smooth_hd_whd_sd = 2; // 20 ms per samples, so sd is 40 ms
  int* res;
  int* clu;
  double* x_whl;
  double* col_1;
  double* col_2;
  double* x_spike;
  int* cells;
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int* start_interval_index; // index of the first res value in the interval
  int* end_interval_index; // index of the last res value in the interval
  int num_cells; // number of cells to process
  // number of data point in each array for the pointers above
  int res_lines = 0;
  int clu_lines = 0;
  int whl_lines = 0;
  int cell_lines = 0;
  int interval_lines=0;
  int num_columns_whd;
  // pointers to arrays to store the histograms, I should change map or field to histogram
  double* occ_map;
  double* one_place_field;
  double* all_place_fields;
  /// pointers to store circular stats
  int num_valid_spikes; // number of value in arrays
  double mean_direction; // to store the mean
  double mean_vector_length;
  double rayleigh_p;
  double peak_rate;
  int target_cell; // clu no
  // values that depends on the sampling rate of whl and res
  double ms_per_sample = (double)res_samples_per_whl_sample/((double)res_sampling_rate/1000); 
  // variables for the number of bins in histograms
  int range=360; // for the 360 deg
  int num_bins; // in the histogram

  if (smoothing_factor < 0 )
    {
      cerr << prog_name << ": smoothing factor should be 0 are larger\n";
      return (1);
    }
  if (degrees_per_bin < 1 || degrees_per_bin > range)
    {
      cerr << prog_name << ": deg_per_bin needs to be from 1 to "<< range << "\n";
      return (1);
    }
  if(with_r_opt)
    {
      if (num_repetitions < 1)
	{
	  cerr << prog_name << ": number of repetitions of output should be larger than 1; it was" << num_repetitions << '\n';
	  return (1);
	}
    }
  if (with_s_opt)
    {
      if (res_sampling_rate <= 0)
	{
	  cerr << prog_name << ": sampling rate should be larger than 0; it was" << res_sampling_rate << '\n';
	  return (1);
	}
    }
  if (with_w_opt)
    {
      if(res_samples_per_whl_sample<=0)
	{
	  cerr << prog_name << ": res_samples_per_whl_sample should be larger than 0; it was" << res_samples_per_whl_sample << '\n';
	  return (1);
	}
    }
  
  if (with_S_opt==true&& with_i_opt==true)
    {
      cerr << prog_name << ": don't use -S and -i as the shuffling will not make sense\n";
      cerr << "Instead run the program on individual trials, e.g. head_direction mg1921-01112014_01.res mg1921-01112014_01.clu mg1921-01112014_01.whd 3 10 -S\n";
      return(1);
    }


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
  //////////////////////////////////////////////////////////////////
  //////////////// read the whd file, one or three columns /////////
  //////////////////////////////////////////////////////////////////
  if(! file_length(prog_name,whl_file_name, whl_lines))
    {
      delete[] res;
      delete[] clu;
      return 1;
    }
  // check if the file has one or 3 columns
  file_num_columns(prog_name,whl_file_name, num_columns_whd);
  if ((num_columns_whd != 1) && (num_columns_whd != 3))
    {
      cerr << prog_name << ": whd needs to be 1 or 3 columns\n";
      cerr << "now it has " << num_columns_whd << '\n';
      delete[] res;
      delete[] clu;
      return 1;
    }
  x_whl = new double[whl_lines];
  if (num_columns_whd==1)
    {
      if(! read_one_column_file(prog_name, whl_file_name, x_whl, whl_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] x_whl;
	  return 1;
	}
    }
  if (num_columns_whd==3)
    {
      col_1 = new double[whl_lines];
      col_2 = new double[whl_lines];
      if(! read_three_columns_file(prog_name, whl_file_name, col_1,col_2,x_whl, whl_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] x_whl;
	  delete[] col_1;
	  delete[] col_2;
	  return 1;
	}
      delete[] col_1;// don't need that any more
      delete[] col_2;
    }
  // check that values are -1 or between 0 and 360, there should be no 360
  for (int i = 0; i < whl_lines; i++)
    {
      if (x_whl[i] != -1 && (x_whl[i] < 0 || x_whl[i] >= 360))
	{
	  if (x_whl[i]!=360)
	    {
	      cerr << prog_name << ": values in " << whl_file_name
		   << " should be -1 or between 0 and 360 \n"
		   << "value " << x_whl[i] << " set to -1\n";
	      x_whl[i]=-1;
	    }
	  else
	    {
	      x_whl[i]=0; // 360 = 0, but we need 0 for array
	    }
	}
    }

  smooth_double_gaussian_degrees(prog_name,x_whl, whl_lines,smooth_hd_whd_sd,-1.0);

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
  /////////////////////////////////////////////////////////
  // make sure the intervals are sorted chronologically////
  /////////////////////////////////////////////////////////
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
  ////////////////////////////////////////////////////////////////////////
  // get the index in the res file for the beginning and end of intervals
  ////////////////////////////////////////////////////////////////////////
  start_interval_index = new int[interval_lines];
  end_interval_index = new int[interval_lines];
  res_index_for_intervals(prog_name, 
			  interval_lines,
			  start_interval,
			  end_interval, 
			  res_lines, 
			  res,
			  start_interval_index,
			  end_interval_index);
  /////////////////////////////////////////////////////////////////////////
  ///////// set the size of the histograms ///////////////
  /////////////////////////////////////////////////////////////////////////
  if (range%degrees_per_bin!=0)
    {
      cerr << prog_name << ": 360/" << degrees_per_bin << " is not an integer\n";
      while(range%degrees_per_bin!=0)
	{degrees_per_bin++;}
      cerr << "deg_per_bin adjusted to "<< degrees_per_bin << '\n'; 
    }
  num_bins=range*num_repetitions/degrees_per_bin;
  ///////////////////////////////////////////////////////////////////////
  //// if using intervals, set the res value outside intervals to -1 ////
  ///////////////////////////////////////////////////////////////////////
  if (with_i_opt==true)
    {
      set_res_outside_interval_to_minus_one(interval_lines,
					    start_interval_index,
					    end_interval_index,
					    res_lines,
					    res);
    }
  //////////////////////////////////////////////////////////////////////////
  ///          get the x  of every spikes                 ////
  //////////////////////////////////////////////////////////////////////////
  x_spike = new double[res_lines];
  spike_head_direction(prog_name,
		       x_whl,
		       whl_lines,
		       res,
		       res_lines,
		       x_spike,
		       res_samples_per_whl_sample);


  /////////////////////////////////////////////////////////////////////
  ///        get the occupancy map                                /////
  //////////////////////////////////////////////////////////////////////
  occ_map = new double[num_bins];
  occupancy_histogram(num_bins,
		      degrees_per_bin,
		      x_whl,
		      whl_lines,
		      occ_map,
		      ms_per_sample,
		      start_interval,
		      end_interval,
		      interval_lines,
		      res_samples_per_whl_sample,
		      num_repetitions
		      );

  smooth_double_gaussian_circular(prog_name,occ_map,num_bins,smoothing_factor,-1);
  ///////////////////////////////////////////////////////////////////
  /// get the place field for every cell                           ////
  ////////////////////////////////////////////////////////////////////
  all_place_fields = new double[num_bins * num_cells];
  for(int i = 0; i < num_cells; i++)
    {
      target_cell = i +1;
      // use a pointer to place give the address for each cell
      one_place_field = all_place_fields + (i*num_bins);
      create_place_field_linear(num_bins,
				degrees_per_bin, 
				x_spike, 
				clu,
				res_lines,
				target_cell,
				occ_map,
				one_place_field,
				num_repetitions
				);
      smooth_double_gaussian_circular(prog_name,one_place_field,num_bins,smoothing_factor,-1);
    }
  
  if (with_v_opt == false&&with_S_opt==false&&with_h_opt==false)// user wants histogram
    {
      ////////////////////////////////////////////////////////////////
      ///      print to std::cout                        ////
      ////////////////////////////////////////////////////////////////
      for (int i = 0; i < cell_lines; i++)
	{
	  target_cell = cells[i];
	  for(int x = 0; x < num_bins; x++)
	    {
	      cout << target_cell << ' '
		   << x*degrees_per_bin << ' ' ;
	      cout <<  all_place_fields[x + (num_bins * (target_cell-1))] << '\n'; 
	    }
	}
    }

  if(with_h_opt==true) // print clu res hd
    {
      for (int i = 0; i < cell_lines; i++)
	{
	  target_cell = cells[i];
	  for(int j = 0; j < res_lines; j++)
	    {
	      if(clu[j]==target_cell)
		cout << target_cell << " " << res[j] << " " << x_spike[j] << '\n';
	    }
	}
    }

  if(with_v_opt==true) // user wants the vector length of the circular distribution of firing rate
    {
      for (int i = 0; i < cell_lines; i++)
	{
	  target_cell = cells[i];
	  one_place_field = all_place_fields+(num_bins*(target_cell-1));
	  
	  // get the number of valid spikes for that neuron
	  num_valid_spikes=num_valid_spikes_for_cell(prog_name, x_spike, clu, res_lines,target_cell,-1);
	  
	  // get the maximum firing rate in the histogram, add this also to shuffled data
	  peak_rate=find_max(num_bins,one_place_field);
	  
	  circ_stats_firing_rate_histogram(prog_name,
					   one_place_field,
					   num_bins/num_repetitions,
					   num_valid_spikes, 
					   mean_direction,
					   mean_vector_length, rayleigh_p);
	  
	  cout << target_cell << ' ' 
	       << num_valid_spikes << ' ' << mean_direction << ' ' << mean_vector_length << ' ' << rayleigh_p << ' ' << peak_rate << '\n';
	  
	}
    }
  if (with_S_opt==true)
    {// do some shuffling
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
      for(int shift = 0; shift < number_shufflings;shift++)
	{
	  for (int i = 0; i < res_lines; i++)
	    { // if that is not done, the min_shift_ms will not work properly
	      res[i]=ori_res[i];
	      clu[i]=ori_clu[i];
	    }
	  shift_spike_train(res, clu,res_lines, res_sampling_rate,min_shift_ms);
	  spike_head_direction(prog_name, x_whl, whl_lines, res, res_lines, x_spike, res_samples_per_whl_sample);
	  for(int i = 0; i < num_cells; i++)
	    {
	      target_cell = i +1;
	      // use a pointer to place give the address for each cell
	      one_place_field = all_place_fields + (i*num_bins);
	      create_place_field_linear(num_bins,
					degrees_per_bin, 
					x_spike, 
					clu,
					res_lines,
					target_cell,
					occ_map,
					one_place_field,
					num_repetitions);
	      smooth_double_gaussian_circular(prog_name,one_place_field,num_bins,smoothing_factor,-1);
	    }


	  for (int i = 0; i < cell_lines; i++)
	    {
	      target_cell = cells[i];
	      one_place_field = all_place_fields+(num_bins*(target_cell-1));
	      // get the number of valid spikes for that neuron
	      num_valid_spikes=num_valid_spikes_for_cell(prog_name, x_spike, clu, res_lines,target_cell,-1);
	      peak_rate=find_max(num_bins,one_place_field);
	      circ_stats_firing_rate_histogram(prog_name,
					       one_place_field,
					       num_bins/num_repetitions,
					       num_valid_spikes, 
					       mean_direction,
					       mean_vector_length, rayleigh_p);
	      cout << target_cell << ' ' 
		   << num_valid_spikes << ' ' << mean_direction << ' ' << mean_vector_length << ' ' << rayleigh_p << ' ' << peak_rate << '\n';
	    }
	}
      delete[] ori_res;
      delete[] ori_clu;
    }
  
  delete[] res; 
  delete[] clu;
  delete[] x_whl;
  delete[] x_spike;
  delete[] cells;
  delete[] start_interval;
  delete[] end_interval;
  delete[] start_interval_index;
  delete[] end_interval_index;
  delete[] occ_map;
  delete[] all_place_fields;
  return 0;
}

