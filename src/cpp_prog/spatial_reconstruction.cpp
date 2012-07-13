/**************************************************************
Copyright (C) 2010 Kevin Allen
spatial_reconstruction
Purpose:make prediction of the animal location based
        on the behavior and brain activity of the animal
        
        prediction method is from 
        Zhang, Ginzburg McNaughton, Terrence and Sejnowski (1998)
            see bayesian 1-step method
        Jensen and Lisman (2000)
            for adding the phase to the bayesian model

        Use the Bayesian Method and assumes that the spikes follow
        a Poisson distribution (which is not true because refractory period,
        burstiness of cells and oscillation modulations)

        The prediction is based on a model 
        This model is composed of the firing maps of all the cells 
        and the occupency map. If the phase of the spike is also used,
        the firing map of each cell is divided according to the phase.

        By default, all the session is used to create the model.
        The option -m allows you to give intervals of res time 
        for which the model is based on

        By default, the reconstruction is performed for all the session.
        The option -r allows you to give intervals of res time for 
        which the reconstruction is done


Compile:g++ -Wall -g -o spatial_reconstruction spatial_reconstruction.cpp ../../lib/libelectro.a
Author:Kevin Allen
Dated:22.12.2008
***************************************************************/
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <unistd.h> // gnu c library
#include <math.h>
#include <time.h>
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
  bool with_r_opt=false;
  bool with_m_opt=false;
  bool with_f_opt=false;
  bool with_p_opt=false;
  bool with_z_opt=false;
  bool with_s_opt=false; // simulation with circular shift of firing map 
  bool with_P_opt=false; // proportion of maps that should be shifted
  bool with_X_opt=false; // maximum possible shift in bin
  bool with_Y_opt=false; // maximum possible shift in bin
  bool with_M_opt=false; // print the maps used in the model
  string prog_name=argv[0];
  int num_arg_needed=8;
  int non_opt_arguments; // given by the user
  string cell_file_name; // list of cells
  string interval_file_name; // list of intervals
  string reconstruction_file_name; // list of intervals for reconstruction
  string model_file_name; // list of intervals for reconstruction
  string cycle_file_name; //for the p option,  to get the phase of each spike
  double pix_per_cm=1; // for the o option, 1 by default
  int num_bins_cycle=1; // for the b option
  double proportion_shitted_maps_for_simulation = .20;
  int maximum_possible_x_shift_bin=0;
  int maximum_possible_y_shift_bin=0;

  int x_bins_opt;
  int y_bins_opt;
  int min_num_spikes_prediction=0; 
  int step_forward_ms_opt;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "c:f:i:o:x:y:t:r:m:p:b:zsP:X:Y:M")) != -1)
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
	case 'p':
	  {
	    with_p_opt=true;
	    cycle_file_name=optarg;
	    break;
	  }
	case 'o':
	  {
	    pix_per_cm=atof(optarg);
	    break;
	  }
	case 'b':
	  {
	    num_bins_cycle=atoi(optarg);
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
	    min_num_spikes_prediction=atoi(optarg);
	    break;
	  }
	case 'f':
	  {
	    with_f_opt=true;
	    step_forward_ms_opt=atoi(optarg);
	    break;
	  }
	case  'r':
	  {
	    with_r_opt=true;
	    reconstruction_file_name=optarg;
	    break;
	  }
	case  'm':
	  {
	    with_m_opt=true;
	    model_file_name=optarg;
	    break;
	  }
	case 'z':
	  {
	    with_z_opt=true;
	    break;
	  }
	case  's':
	  {
	    with_s_opt=true;
	    break;
	  }
	case  'P':
	  {
	    with_P_opt=true;
	    proportion_shitted_maps_for_simulation = atof(optarg);
	    break;
	  }
	case  'X':
	  {
	    with_X_opt=true;
	    maximum_possible_x_shift_bin=atoi(optarg);
	    break;
	  }

	case  'Y':
	  {
	    with_Y_opt=true;
	    maximum_possible_y_shift_bin=atoi(optarg);
	    break;
	  }
	case  'M':
	  {
	    with_M_opt=true;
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
	   << "pixels_per_bin_x pixels_per_bin_y sampling_rate window_size_ms [-c <file_cell_list>] [-i <file_interval_list>] [-t <min_num_spikes>] [-r <interval_reconstruction_file_name>] [-m <interval_model_file_name]"
	   << "\n \n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu jc24-1404-0405.whl 1.5 12 12 20000 200" << '\n';
      cerr << '\n';
      cerr <<"Option -c, then give the name of a file with list of cells\n";
      cerr <<"Option -i, then give the name of a file with a list of intervals, limit the program to these intervals\n";
      cerr <<"Option -t, then give a minimum number of spikes in windows to make reconstruction\n";
      cerr <<"Option -r, then give the name of a file with a list of intervals in which the spatial reconstruction is performed\n";
      cerr <<"Option -m, then give the name of a file with a list of intervals in which the model for reconstruction is done\n";
      cerr <<"Option -f, step forward in ms between windows\n";
      cerr <<"Option -o, then give the number of pixels per cm to get output in cm\n";
      cerr <<"Option -p, then give the name of a file with the beginning and end of each oscillation\n";
      cerr <<"Option -b, then give the number of bins per cylce for the oscillation\n";
      cerr <<"Option -z, print the sum of probability map for all prediction\n";
      cerr <<"Option -s, do a simulation by shifting the firing maps of some cells\n";
      cerr <<"Option -P, give the proportion of map to shift for simulation, needed if using -s\n";
      cerr <<"Option -X, give the maximum possible x map shift for simulation (in bins), needed if using -s\n";
      cerr <<"Option -Y, give the maximum possible y map shift for simulation (in bins), needed if using -s\n";
      cerr <<"Option -M, print the maps in the model\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n";
      cerr <<"file_interval is a list of intervals, two intergers per line with a blank space in between\n"
	   << "output: res_start res_end xr yr x y error_distance error_heading num_spikes reconstruction_interval_number\n\n";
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
  int sampling_rate;
  int window_size_ms;
  int window_size_res;
  res_file_name = argv[optind];
  clu_file_name = argv[optind+1];
  whl_file_name = argv[optind+2];
  sscanf(argv[optind+3], "%lf", &smoothing_factor);
  sscanf(argv[optind+4], "%d", &pixels_per_bin_x);
  sscanf(argv[optind+5], "%d", &pixels_per_bin_y);
  sscanf(argv[optind+6], "%d", &sampling_rate);
  sscanf(argv[optind+7], "%d", &window_size_ms);

  // pointers to array for the data of the files
  int* res;
  int* clu;
  double* phase_spike; // to store the phase of each spike
  int* beg_cycle; // to store the beginning of each cycle
  int* end_cycle;
  int* cells; // cell list
  double* x_whl;
  double* y_whl;
  double* x_spike; // position of spikes
  double* y_spike;

  // for the reconstruction
  int start_window;
  int end_window;
  int step_forward;
  int start_window_index;
  int end_window_index;
  int mid_window; 
  int* num_spikes_in_window;
  double max_probability;
  int max_probability_index;
  double predicted_x_position;
  double predicted_y_position;
  double recorded_x_position;
  double recorded_y_position;
  double error_distance;
  double error_heading;
  double* p_n_x_one_predictor;
  double* sum_fr_at_position;
  double* minus_t_x_sum_fr_at_position;
    int sum_spikes_in_window = 0;
  bool flag = false;
  int window_no = 1;

  ///// the arrays holding intervals 
    // from -i option, if not in these intervals, will be ignored
  int* start_interval; // store the values from the interval file
  int* end_interval;
  // from -m option, intervals for building the model
  int* model_start_interval;
  int* model_end_interval;
  // from -r option, intervals for the reconstruction
  int* reconstruction_start_interval; // store the values from the interval file
  int* reconstruction_end_interval;
  // from combining -i and -m  intervals
  int* interval_x_model_start_interval;
  int* interval_x_model_end_interval;
  // from combining -i and -r intervals
  int* interval_x_reconstruction_start_interval;
  int* interval_x_reconstruction_end_interval;
  
  int num_cells; // from the clu file
  int num_predictors; // =num_cells*num_bins_cycle
  // to know how many lines there are in each file
  int res_lines = 0;
  int clu_lines = 0;
  int whl_lines = 0;
  int cell_lines = 0;
  int interval_lines = 0;
  int model_lines = 0;
  int reconstruction_lines = 0;
  int interval_x_model_lines = 0;
  int interval_x_reconstruction_lines=0;
  int cycle_lines;

  // pointers to arrays to store the different maps
  double* occ_map; // occupency map
  double* occ_probability_map; // occupency map in probability
  double* p_n_x;
  double* reconstruction_probability_map; // probability for each spatial location
  double* sum_reconstruction_probability_map;
  double* one_place_field; // firing rate map
  bool* empty_map; // if there is at least a spike in the map = true
  int num_max_prob_not_zero=0;
  int num_max_prob_zero=0;
  double percent_max_prob_zero=0;
  double percent_empty_map;
  int map_index; 
  double* all_place_fields;
  int target_cell; // clu no
  double min_phase; // to make firing map for different bins of phase
  double max_phase; // to make firing map for different bins of phase
  double deg_per_bin=360/(double)num_bins_cycle; // for the phase of spikes
  

  ///////// variables that set the size of the maps ///////////////
  /// variables are assigned a value after reading whl file ///////
  int num_bins_x; // number of bins in x dimension in each map
  int num_bins_y; // 
  int total_bins; // nummber of bins in one map
  int res_samples_per_whl_sample=512; // relative to res sampling
  int res_sampling_rate=20000; // in hz
  double ms_per_sample = (double)res_samples_per_whl_sample/((double)res_sampling_rate/1000); 
  double ms_per_res = 1000/(double)res_sampling_rate;
  // 512 samples per frame, 20 samples per ms
  double sec_per_window=window_size_res*ms_per_res/1000;



  ///// for shift map simulation
  int num_shifted_cells;
  bool* is_shifted; // true or false depending on whether a cell should be shifted
  int* num_x_bins_shift_per_cell; // should be positive or negative
  int* num_y_bins_shift_per_cell; // should be positive or negative


  // check the validity of the arguments
  if(sampling_rate<=0)
    {
      cerr << prog_name << ": sampling_rate should be larger than 0 but is " << sampling_rate << '\n';
      return 1;
    }
  if(window_size_ms<=0)
    {
      cerr << prog_name << ": window_size_ms should be larger than 0 but is " << window_size_ms << '\n';
    }

  if (pix_per_cm<0)
    {
      cerr << prog_name << ": pix_per_cm needs to be larger than 0: " << pix_per_cm << '\n';
      return 1; 
    }

  if (num_bins_cycle<1)
    {
      cerr << prog_name << ": num_bins_cycle needs to be larger than 0: " << num_bins_cycle << '\n';
      return 1; 
    }



  if (with_s_opt==true)
    {
      if (with_P_opt==false)
	{
	  cerr << prog_name << ": you need to use -P if you are using -s\n";
	  return 1;
	}
      if (with_X_opt==false)
	{
	  cerr << prog_name << ": you need to use -X if you are using -s\n";
	  return 1;
	}
      if (with_Y_opt==false)
	{
	  cerr << prog_name << ": you need to use -Y if you are using -s\n";
	  return 1;
	}
    }
  if (with_P_opt==true)
    {
      if (proportion_shitted_maps_for_simulation <0 ||   proportion_shitted_maps_for_simulation > 1 )
	{
	  cerr << prog_name << ": proportion_shitted_maps_for_simulation should be from 0 to 1 but is " << proportion_shitted_maps_for_simulation << "\n";
	  return 1;
	}
    }
  if (with_X_opt==true)
    {
      if(maximum_possible_x_shift_bin<0)
	{
	  cerr << prog_name << ": maximum_possible_x_shift_bin should not be negative but it is " << maximum_possible_x_shift_bin << '\n';
	  return 1; 
	}
    }
  if (with_Y_opt==true)
    {
      if(maximum_possible_y_shift_bin<0)
	{
	  cerr << prog_name << ": maximum_possible_y_shift_bin should not be negative but it is " << maximum_possible_y_shift_bin << '\n';
	  return 1; 
	}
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
    }
  else // if the option cell list was not given, just create a list of all the cells in clu file
    {
      cell_lines = num_cells -1; // to remove the cluster of noise
      cells = new int[cell_lines];
      for (int i = 1; i < num_cells; i++)
	{
	  cells[i]=i+1; // start at cluster #2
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

  ///////////////////////////////////////////////////////////
  /////////// read the cycles for the phase of spikes////////
  ///////////////////////////////////////////////////////////
  if (with_p_opt==true)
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
      // get memory
      beg_cycle = new int[cycle_lines];
      end_cycle = new int[cycle_lines];
      if(! read_two_columns_file(prog_name, cycle_file_name, beg_cycle, end_cycle, cycle_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] x_whl;
	  delete[] y_whl;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] beg_cycle;
	  delete[] end_cycle;
	  return 1;
	}
    }
  else
    {
      // there is no phase information given, one big cycle for the day!
      // then all the spike will have a phase between 0 and 360
      // if only one band per cycle is used, no phase info will be used for prediction
      cycle_lines=1;
      beg_cycle = new  int[cycle_lines];
      end_cycle = new int [cycle_lines];
      beg_cycle[0]= 0;
      end_cycle[0]= res[res_lines-1] + 1; // get the largest res value and add 1 to analys all spikes
    }
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,cycle_lines,beg_cycle,end_cycle))
    {
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] x_whl;
      delete[] y_whl;
      delete[] start_interval;
      delete[] end_interval;
      delete[] beg_cycle;
      delete[] end_cycle;
      return 1;
    }


  ///////////////////////////////////////////////////////////
  /////////// read the interval for the reconstruction //////
  ///////////////////////////////////////////////////////////
  if(with_r_opt==true)
    {
      if(! file_length(prog_name,reconstruction_file_name, reconstruction_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] x_whl;
	  delete[] y_whl;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] beg_cycle;
	  delete[] end_cycle;
	  return 1;
	}
      // get the data in the array res_data
      reconstruction_start_interval = new  int[reconstruction_lines];
      reconstruction_end_interval = new int [reconstruction_lines];
      if(! read_two_columns_file(prog_name, 
				 reconstruction_file_name, 
				 reconstruction_start_interval, 
				 reconstruction_end_interval, 
				 reconstruction_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] x_whl;
	  delete[] y_whl;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] beg_cycle;
	  delete[] end_cycle;
	  delete[] reconstruction_start_interval;
	  delete[] reconstruction_end_interval;
	  return 1;
	}
    }
  else // if the option interval was not given, make an interval covering all session
    {
      reconstruction_lines=1;
      reconstruction_start_interval = new  int[reconstruction_lines];
      reconstruction_end_interval = new int [reconstruction_lines];
      reconstruction_start_interval[0]= 0;
      reconstruction_end_interval[0] = res[res_lines-1] + 1; // get the largest res value and add 1 to analys all spikes
    }
  
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,reconstruction_lines,reconstruction_start_interval,reconstruction_end_interval))
    {
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] x_whl;
	  delete[] y_whl;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] beg_cycle;
	  delete[] end_cycle;
	  delete[] reconstruction_start_interval;
	  delete[] reconstruction_end_interval;
	  return 1;
    }
///////////////////////////////////////////////////////////////////////
//// read the intervals to construct the model for prediction      ///
///////////////////////////////////////////////////////////////////////
  if(with_m_opt==true)
    {
      if(! file_length(prog_name,model_file_name, model_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] x_whl;
	  delete[] y_whl;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] beg_cycle;
	  delete[] end_cycle;
	  delete[] reconstruction_start_interval;
	  delete[] reconstruction_end_interval;
	  return 1;
	}
      // get the data in the array res_data
      model_start_interval = new  int[model_lines];
      model_end_interval = new int [model_lines];
      if(! read_two_columns_file(prog_name, 
				 model_file_name, 
				 model_start_interval, 
				 model_end_interval, 
				 model_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] x_whl;
	  delete[] y_whl;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] beg_cycle;
	  delete[] end_cycle;
	  delete[] reconstruction_start_interval;
	  delete[] reconstruction_end_interval;
	  delete[] model_start_interval;
	  delete[] model_end_interval;
	  return 1;
	}
    }
  else // if the option interval was not given, make an interval covering all session
    {
      model_lines=1;
      model_start_interval = new  int[model_lines];
      model_end_interval = new int [model_lines];
      model_start_interval[0]= 0;
      model_end_interval[0] = res[res_lines-1] + 1; // get the largest res value and add 1 to analys all spikes
    }
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,model_lines,model_start_interval,model_end_interval))
    {
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] x_whl;
      delete[] y_whl;
      delete[] start_interval;
      delete[] end_interval;
      delete[] beg_cycle;
      delete[] end_cycle;
      delete[] reconstruction_start_interval;
      delete[] reconstruction_end_interval;
      delete[] model_start_interval;
      delete[] model_end_interval;
      return 1;
    }
  // set the map size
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
  
  
  
  /****************************************************************
  *****************************************************************
  all the data are now in memory and intervals have been checked  
  *****************************************************************
  ****************************************************************/

  window_size_res=window_size_ms*(sampling_rate/1000);
  if (with_f_opt==true)
    {step_forward=step_forward_ms_opt*(sampling_rate/1000);}
   else
     {step_forward=window_size_res;}

  
  // allocate memory for model and prediction
  num_predictors=cell_lines*num_bins_cycle;
  occ_map = new double[total_bins]; 
  p_n_x_one_predictor = new double [total_bins];
  sum_fr_at_position = new double [total_bins] ;
  minus_t_x_sum_fr_at_position = new double [total_bins];
  all_place_fields = new double[total_bins * num_predictors];
  x_spike = new double[res_lines];
  y_spike = new double[res_lines];
  phase_spike = new double [res_lines];
  occ_probability_map = new double [total_bins]; // occupency map in probability
  reconstruction_probability_map = new double [total_bins]; // probability for each spatial location
  p_n_x=new double [total_bins]; // probability for each spatial location
  num_spikes_in_window = new int[num_predictors];
  empty_map= new bool [num_predictors];
  
  // if using shift field simulation
  if(with_s_opt)
    {
      is_shifted = new bool [cell_lines]; // true or false depending on whether a cell should be shifted
      num_x_bins_shift_per_cell = new int [cell_lines]; // should be positive or negative
      num_y_bins_shift_per_cell = new int [cell_lines]; // should be positive or negative
      int set_to_negative_shift;
      num_shifted_cells = (int)(cell_lines*proportion_shitted_maps_for_simulation);      // how many maps need to be shifted
      srand(time(NULL));
      set_random_true (is_shifted, cell_lines,num_shifted_cells); // set a subset of maps to be shifted
      for (int i = 0; i < cell_lines; i++) // set a map shift for each map
	{
	  if(is_shifted[i])
	    {
	      if(maximum_possible_x_shift_bin>0)
		{
		  num_x_bins_shift_per_cell[i]=(rand()%maximum_possible_x_shift_bin)+1;
		  set_to_negative_shift=rand()%2;
		  if (set_to_negative_shift==0)
		    {
		      num_x_bins_shift_per_cell[i]=0-num_x_bins_shift_per_cell[i];
		    }
		}
	      else
		{
		  num_x_bins_shift_per_cell[i]=0;
		}

	      if(maximum_possible_y_shift_bin>0)
		{
		  num_y_bins_shift_per_cell[i]=(rand()%maximum_possible_y_shift_bin)+1;
		  set_to_negative_shift=rand()%2;
		  if (set_to_negative_shift==0)
		    {
		      num_y_bins_shift_per_cell[i]=0-num_y_bins_shift_per_cell[i];
		    }
		}
	      else
		{
		  num_y_bins_shift_per_cell[i]=0;
		}
	    }
	  else
	    {
	      num_x_bins_shift_per_cell[i]=0;
	      num_y_bins_shift_per_cell[i]=0;
	    }
	}
    }

  if (with_z_opt)
    {
      sum_reconstruction_probability_map = new double [total_bins];
      for (int i = 0 ; i < total_bins; i++)
	{
	  sum_reconstruction_probability_map[i]=0;
	}
    }

  ///////////////////////////////////////////////
  ///////////////////////////////////////////////
  ///  make the model for the prediction     ////
  ///////////////////////////////////////////////
  ///////////////////////////////////////////////
  // get the intervals on which to do the model
  // ... intervals that are in the -i list and -m list (join with AND logic)
  if ((interval_x_model_lines=num_intervals_after_joining_AND(prog_name,
							      start_interval,
							      end_interval,
							      interval_lines,
							      model_start_interval,
							      model_end_interval,
							      model_lines))==-1)
    {
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] x_whl;
      delete[] y_whl;
      delete[] x_spike;
      delete[] y_spike;
      delete[] phase_spike;
      delete[] occ_map;
      delete[] all_place_fields;
      delete[] start_interval;
      delete[] end_interval;
      delete[] beg_cycle;
      delete[] end_cycle;
      delete[] reconstruction_start_interval;
      delete[] reconstruction_end_interval;
      delete[] model_start_interval;
      delete[] model_end_interval;
      delete[] num_spikes_in_window;
      delete[] p_n_x_one_predictor;
      delete[] sum_fr_at_position;
      delete[] minus_t_x_sum_fr_at_position;
      delete[] empty_map;
      delete[] p_n_x;
      if (with_z_opt)
	{
	  delete[] sum_reconstruction_probability_map;
	}
      return 1;
    }
  interval_x_model_start_interval = new int [interval_x_model_lines];
  interval_x_model_end_interval = new int [interval_x_model_lines];
  join_two_lists_of_intervals_AND(prog_name,
				  start_interval,
				  end_interval,
				  interval_lines,
				  model_start_interval,
				  model_end_interval,
				  model_lines,
				  interval_x_model_start_interval,
				  interval_x_model_end_interval);

  /*
  for (int i = 0; i < interval_x_model_lines; i++)
    {
      cerr << "model: " << interval_x_model_start_interval[i] << " " << interval_x_model_end_interval[i] << '\n';
    }
  */

  // get the spike position within these intervals
  spike_position(prog_name,
		 x_whl,
		 y_whl,
		 whl_lines,
		 res,
		 res_lines,
		 x_spike,
		 y_spike,
		 res_samples_per_whl_sample,
		 interval_x_model_start_interval,
		 interval_x_model_end_interval,
		 interval_x_model_lines);
  // get the phase of all the spikes, no need to do only intervals because position will be -1 anyway
  spike_phase(prog_name,
              beg_cycle,
              end_cycle,
              cycle_lines,
              res,
              res_lines,
              phase_spike);
  occupency_map(num_bins_x,
		num_bins_y, 
		pixels_per_bin_x,
		pixels_per_bin_y,
		x_whl,
		y_whl,
		whl_lines,
		occ_map,
		ms_per_sample,
		interval_x_model_start_interval,
		interval_x_model_end_interval,
		interval_x_model_lines,
		res_samples_per_whl_sample );
  // smooth the occupency map
  smooth_double_gaussian(prog_name,occ_map, num_bins_x, num_bins_y, smoothing_factor, -1.0);
  if (with_z_opt)
    {
      for (int i = 0; i < total_bins; i++)
	{
	  if (occ_map[i]==-1)
	    sum_reconstruction_probability_map[i]=-1;
	}
    }
  // transform occupency map in probability map
  score_to_probability(prog_name,
		       occ_map,
		       occ_probability_map,
		       total_bins);
  // create the place fields for each cell
  for(int i = 0; i < cell_lines; i++)
    {     
      target_cell = cells[i];
      
      for (int j =0; j < num_bins_cycle; j++)
	{
	  min_phase=j*deg_per_bin;
	  max_phase=min_phase+deg_per_bin;
	  // use a pointer to place give the address for each cell
	  map_index=(((i*num_bins_cycle)+j)*total_bins);
	  one_place_field = all_place_fields + map_index;
	  create_place_field_phase_band(num_bins_x,
					num_bins_y, 
					pixels_per_bin_x,
					pixels_per_bin_y,
					x_spike, 
					y_spike,
					clu,
					res_lines,
					target_cell,
					occ_map,
					one_place_field,
					min_phase,
					max_phase,
					phase_spike);
	  
	  // check if we need to shift the map.
	  if (with_s_opt)
	    {
	      if(is_shifted[i])
		{
		  cerr << i << " " << j <<" map shift " <<  is_shifted[i] << " x_shift: " <<  num_x_bins_shift_per_cell[i] << " y_shift: " <<   num_y_bins_shift_per_cell[i] << '\n';
		  shift_map_within_valid_range_x(num_bins_x, num_bins_y, occ_map, one_place_field,num_x_bins_shift_per_cell[i]);
		}
	    }

	  smooth_double_gaussian(prog_name,one_place_field, num_bins_x, num_bins_y, smoothing_factor, -1.0);
	  empty_map[(i*num_bins_cycle)+j]=is_map_empty(total_bins,one_place_field);
	}
    }

  percent_empty_map=0;
  for(int i = 0; i < num_predictors; i++)
    {
      if (empty_map[i]==true)
	{
	  percent_empty_map++; // actually the number for now
	}
    }
  if (percent_empty_map > num_predictors*0.1) // warn the user if this is more than 10 % of predictor
    {                                                                       // can happen for example if a cell never fire at a given theta phase
      cerr << prog_name << ": some predictor maps are empty\n" 
	   << "Number of maps: " << num_predictors << '\n'
	   << "Number of empty maps: " << percent_empty_map << '\n';
      percent_empty_map=percent_empty_map/num_predictors;
      cerr << "Percent of empty maps: " << percent_empty_map << '\n';
      cerr << "The empty maps won't be used in the prediction\n";
    }

  if (with_M_opt)
    {
      // print the map for the prediction
      for(int i = 0; i < cell_lines; i++)
	{     
	  target_cell = cells[i];
	  for (int j =0; j < num_bins_cycle; j++)
	    {
	      map_index=(((i*num_bins_cycle)+j)*total_bins);
	      one_place_field = all_place_fields + map_index;
	      min_phase=j*deg_per_bin;
	      for (int x = 0; x < num_bins_x; x++)
		{
		  for (int y = 0; y < num_bins_y ; y++)
		    {
		      cout << target_cell << min_phase << " " << x << " "  << y << " " << one_place_field[(x*num_bins_y)+y] << '\n';
		    }
		}
	    }
	}
      // end the program here
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] x_whl;
      delete[] y_whl;
      delete[] x_spike;
      delete[] y_spike;
      delete[] phase_spike;
      delete[] occ_map;
      delete[] all_place_fields;
      delete[] start_interval;
      delete[] end_interval;
      delete[] beg_cycle;
      delete[] end_cycle;
      delete[] model_start_interval;
      delete[] model_end_interval;
      delete[] reconstruction_start_interval;
      delete[] reconstruction_end_interval;
      delete[] interval_x_model_start_interval;
      delete[] interval_x_model_end_interval;
      delete[] num_spikes_in_window;
      delete[] p_n_x_one_predictor;
      delete[] sum_fr_at_position;
      delete[] minus_t_x_sum_fr_at_position;
      delete[] empty_map;
      delete[] p_n_x;
      if (with_z_opt)
	{
	  delete[] sum_reconstruction_probability_map;
	}
      if(with_s_opt)
	{
	  delete[] is_shifted;
	  delete[] num_x_bins_shift_per_cell;
	  delete[] num_y_bins_shift_per_cell;
	}
      return 0;
    }

  
  /*********************************************************
  /////////////////////////////////////////////////////////
  ///  make the prediction for the period of interest  ////
  /////////////////////////////////////////////////////////
  ********************************************************/
  // get the intervals for the predictions, -i x -r
  if ((interval_x_reconstruction_lines=num_intervals_after_joining_AND(prog_name,
								       start_interval,
								       end_interval,
								       interval_lines,
								       reconstruction_start_interval,
								       reconstruction_end_interval,
								       reconstruction_lines))==-1)
    {
      delete[] res;
      delete[] clu;
      delete[] cells;
      delete[] x_whl;
      delete[] y_whl;
      delete[] x_spike;
      delete[] y_spike;
      delete[] phase_spike;
      delete[] occ_map;
      delete[] all_place_fields;
      delete[] start_interval;
      delete[] end_interval;
      delete[] beg_cycle;
      delete[] end_cycle;
      delete[] model_start_interval;
      delete[] model_end_interval;
      delete[] reconstruction_start_interval;
      delete[] reconstruction_end_interval;
      delete[] interval_x_model_start_interval;
      delete[] interval_x_model_end_interval;
      delete[] num_spikes_in_window;
      delete[] p_n_x_one_predictor;
      delete[] sum_fr_at_position;
      delete[] minus_t_x_sum_fr_at_position;
      delete[] empty_map;
      delete[] p_n_x;
      if (with_z_opt)
	{
	  delete[] sum_reconstruction_probability_map;
	}
      if(with_s_opt)
	{
	  delete[] is_shifted;
	  delete[] num_x_bins_shift_per_cell;
	  delete[] num_y_bins_shift_per_cell;
	}
      return 1;
    }
  interval_x_reconstruction_start_interval = new int [interval_x_reconstruction_lines];
  interval_x_reconstruction_end_interval = new int [interval_x_reconstruction_lines];
  join_two_lists_of_intervals_AND(prog_name,
				  start_interval,
				  end_interval,
				  interval_lines,
				  reconstruction_start_interval,
				  reconstruction_end_interval,
				  reconstruction_lines,
				  interval_x_reconstruction_start_interval,
				  interval_x_reconstruction_end_interval);
  
  // loop for all the intervals in which reconstruction is needed
  for (int i = 0; i < interval_x_reconstruction_lines; i++)
    {
      start_window=interval_x_reconstruction_start_interval[i];
      end_window=start_window+window_size_res;
      mid_window=(int)((start_window+end_window)/2);
      /////////////////////////////////////////////
      // loop for all the windows in that interval
      while(end_window<interval_x_reconstruction_end_interval[i])
	{
	  // get the recorded position and do prediction if valid
	  get_x_and_y_position_from_res(prog_name,
					num_bins_x,
					num_bins_y,
					pixels_per_bin_x,
					pixels_per_bin_y,
					mid_window,
					x_whl,
					y_whl,
					whl_lines,
					res_samples_per_whl_sample,
					recorded_x_position,
					recorded_y_position);
	  if (recorded_x_position != -1 || recorded_y_position != -1)
	    {
	      // get the index for the window for res
	      res_index_for_one_interval(prog_name,
					 start_window, 
					 end_window, 
					 res_lines, 
					 res, 
					 start_window_index,
					 end_window_index);
	      // get the number of spikes for each cell in the window
	      sum_spikes_in_window=0;
	      for(int j = 0; j < cell_lines; j++)
		{
		  target_cell = cells[j];
		  for (int k = 0; k < num_bins_cycle; k++)
		    {
		      // only valid maps
		      if (empty_map[j*num_bins_cycle+k]==false)
			{
			  min_phase=k*deg_per_bin;
			  max_phase=min_phase+deg_per_bin;
			  map_index=(j*num_bins_cycle)+k;
			  num_spikes_in_window[map_index]=get_num_spikes_one_cell_phase_band(prog_name,
											     target_cell,
											     start_window_index,
											     end_window_index,
											     res,
											     clu,
											     res_lines,
											     min_phase,
											     max_phase,
											 phase_spike);
			  sum_spikes_in_window += num_spikes_in_window[map_index];
			}
		    }
		}
	      //if there is enough spikes in the window, do the prediction
	      if (sum_spikes_in_window>= min_num_spikes_prediction)
		{
		  // loop for all the spatial bins, and calculate probablility of being there
		  for (int j = 0 ; j < total_bins; j++)
		    {
		      if (occ_probability_map[j]==-1)
			{ 
			  // so set to -1 to save time
			  reconstruction_probability_map[j]=-1;
			}
		      else
			{
			  // if pow(one_place_field[j],num_spikes_in_window[map_index]) == 0 for one predictor, then all will be 0
			  // that will happed if one_place_field[j] == 0 and num_spikes_in_window[map_index]>0
			  // this condition would need to happen in all valid bins???? makes no sense
			  p_n_x[j]=0;
			  flag=false;
			  for(int k = 0; k < cell_lines; k++)
			    {
			      for (int l = 0; l < num_bins_cycle; l++)
				{
				  if (empty_map[k*num_bins_cycle+l]== false)
				    {
				      map_index=(k*num_bins_cycle)+l;
				      one_place_field = all_place_fields + (map_index*total_bins);
				      p_n_x_one_predictor[j]=(pow(sec_per_window *one_place_field[j],num_spikes_in_window[map_index])  /  factorial(num_spikes_in_window[map_index]))* exp( (0-sec_per_window)*one_place_field[j]);
				      if (flag==false)
					{
					  p_n_x[j]=p_n_x_one_predictor[j];
					  flag=true;
					}
				      else
					{
					  p_n_x[j]*=p_n_x_one_predictor[j];
					}
				    }
				}
			    }
			  reconstruction_probability_map[j]=occ_probability_map[j] *  p_n_x[j];
			}
		    }
		  // smooth the reconstruction_probability_map
		  smooth_double_gaussian(prog_name,reconstruction_probability_map, num_bins_x, num_bins_y, smoothing_factor, -1.0);
		  
		  // transform the score in probability
		  score_to_probability(prog_name,
		  		       reconstruction_probability_map,
		  		       total_bins);
		  if (with_z_opt)
		    {
		      for (int j = 0; j < total_bins; j++)
			{
			  if (sum_reconstruction_probability_map[j]!=-1)
			    sum_reconstruction_probability_map[j]= sum_reconstruction_probability_map[j]+reconstruction_probability_map[j];
			}
		    }
		  // find the bin with the highest probability
		  max_probability_index=find_max_index(total_bins,reconstruction_probability_map);
		  max_probability=find_max(total_bins,reconstruction_probability_map);
		  
		  if(max_probability>0) // update position only if there is a probability larger than 0
		    {
		      get_x_and_y_position_from_index(num_bins_x,
						      num_bins_y,
						      pixels_per_bin_x,
						      pixels_per_bin_y,
						      max_probability_index,
						      predicted_x_position,
						      predicted_y_position);
		    }
		  error_distance=distance(predicted_x_position,predicted_y_position,recorded_x_position,recorded_y_position);
		  error_heading= hux_heading(predicted_x_position-recorded_x_position,predicted_y_position-recorded_y_position);		  
		  if (max_probability==0)
		    {
		      num_max_prob_zero++;
		    }
		  else
		    {
		      num_max_prob_not_zero++;
		    }
	       
		  /*
		      if (num_max_prob_not_zero==120)
			{
			  for (int x = 0; x < num_bins_x; x++)
			    {
			      for (int y = 0; y < num_bins_y ; y++)
				{
				  cout << "0 " << x << " " <<  y  << " " << reconstruction_probability_map[(x*num_bins_y)+y] << '\n';
				}
			    }
			  return 1;
			}
		  */
		  // print the output for that window

		  if (with_z_opt==false)
		    {
		      cout << start_window << " " 
			   << end_window << " " 
			   << predicted_x_position/pix_per_cm << " " 
			   << predicted_y_position/pix_per_cm << " " 
			   << recorded_x_position/pix_per_cm << " " 
			   << recorded_y_position/pix_per_cm << " " 
			   << error_distance/pix_per_cm << " "
			   << error_heading << " " 
			   << sum_spikes_in_window << " "
			   << i << " "  // to print the interval number
			   << max_probability << '\n';
		    }
		}
	    }
	  // go to the next window
	  start_window=start_window+step_forward;
	  end_window=end_window+step_forward;
	  mid_window=(int)((start_window+end_window)/2);
	  window_no++;
	}
    }
  if (with_z_opt)
    {
      for (int x = 0; x < num_bins_x; x++)
	{
	  for (int y = 0; y < num_bins_y ; y++)
	    {
	      cout << "0 " << x << " " <<  y  << " " << sum_reconstruction_probability_map[(x*num_bins_y)+y] << '\n';
	    }
	}
    }

  percent_max_prob_zero=(100*(double)num_max_prob_zero/((double)num_max_prob_not_zero+num_max_prob_zero));
  if (percent_max_prob_zero>0)
    {		 
      cerr << "Percent of prediction where max_probablility equals 0: " 
	   << percent_max_prob_zero << '\n';
    }
      
  delete[] res;
  delete[] clu;
  delete[] cells;
  delete[] x_whl;
  delete[] y_whl;
  delete[] x_spike;
  delete[] y_spike;
  delete[] phase_spike;
  delete[] occ_map;
  delete[] all_place_fields;
  delete[] start_interval;
  delete[] end_interval;
  delete[] beg_cycle;
  delete[] end_cycle;
  delete[] reconstruction_start_interval;
  delete[] reconstruction_end_interval;
  delete[] model_start_interval;
  delete[] model_end_interval;
  delete[] interval_x_model_start_interval;
  delete[] interval_x_model_end_interval;
  delete[] interval_x_reconstruction_start_interval;
  delete[] interval_x_reconstruction_end_interval;
  delete[] num_spikes_in_window;
  delete[] p_n_x_one_predictor;
  delete[] sum_fr_at_position;
  delete[] minus_t_x_sum_fr_at_position;
  delete[] empty_map;
  delete[] p_n_x;
  if (with_z_opt)
    {
      delete[] sum_reconstruction_probability_map;
    }
  if(with_s_opt)
    {
      delete[] is_shifted;
      delete[] num_x_bins_shift_per_cell;
      delete[] num_y_bins_shift_per_cell;
    }
  return 0;
}
