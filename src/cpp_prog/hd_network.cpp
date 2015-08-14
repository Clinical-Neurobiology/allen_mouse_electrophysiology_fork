/**************************************************************
Copyright (C) 2014 Kevin Allen
Purpose: infer the orientation of the hd network from the iRate
         of head direction cells

Author:Kevin Allen
Date:10.10.2014
***************************************************************/
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <assert.h>
#include <math.h>
#include <iomanip>
#include <unistd.h> // gnu c library
#include "libelectro.h"
#include "../../config.h"
using namespace std;

// function to sort double with qsort
int cmp(const void *x, const void *y)
{
  double xx = *(double*)x, yy = *(double*)y;
  if (xx < yy) return -1;
  if (xx > yy) return  1;
  return 0;
}

// structure to hold hiRate_event data
struct hiRate_event
{
  int start_index;
  int peak_index;
  int end_index;
  int event_length;
  int peak_res;
  double iRate_peak;
  int clu;
  double phase;
  double hd;
  double x;
  double y;
  double network_world_angle;
  double network_world_angle_linear;
  double drift;
  int trial_no;
  double trial_time_sec;
  int pre_clu;
  int jump;

  // path variable for each event
  double path_duration_ms; // 
  double path_distance_cm;
  double mean_linear_velocity;
  double median_linear_velocity;
  double angular_distance;
  double mean_angular_velocity;
  double median_angular_velocity;
  double sum_angular_mvt; 
};

struct time_window
{
  int trial_no;
  int num_hiRate;
  double mid_time;
  double start_time;
  double end_time;
  double network_slope;
  double network_r;
  double network_intercept;
  double path_distance_cm;
  double mean_linear_velocity;
  double median_linear_velocity;
  double angular_distance;
  double mean_angular_velocity;
  double median_angular_velocity;
  double sum_angular_mvt;
};


// function to sort hiRate_event based on peak_res with qsort
static int cmp_hiRate(const void *p1, const void *p2)
{
  int y1 = ((const struct hiRate_event*)p1)->peak_res;
  int y2 = ((const struct hiRate_event*)p2)->peak_res;
  if (y1 < y2)
    return -1;
  if (y1 > y2)
    return 1;
  return 0;
}




/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  // parce the arguments from the command line
  int num_arg_needed=7; // required
  int non_opt_arguments; // given by the user
  int res_samples_per_whd_sample=400; // relative to res sampling

  double smooth_crosscorrelation_hd=1;
  double smooth_hd_whd_sd=5;
  double smooth_xy_whd_sd=5;
  double smooth_angular_speed_sd=5;
  double smooth_linear_speed_sd=5;
  double smooth_occ_histo=1;
  double px_per_cm=10;
  int degrees_per_bin=10;
  int range=360;
  double min_isi_ms=0;
  double max_isi_ms=5000;
  double window_size_ms = 30000;
  double sliding_ms = 10000;
  bool with_i_opt=false;
  bool with_c_opt=false;
  bool with_p_opt=false;
  bool with_e_opt=false;
  bool with_t_opt=false;
  bool with_h_opt=false;
  bool with_I_opt=false;
  bool with_n_opt=false;
  bool with_W_opt=false;
  bool with_H_opt=false;
  bool with_r_opt=false;
  bool with_R_opt=false;
  bool with_S_opt=false;
  string interval_file_name;
  string head_turns_file_name;
  string trial_file_name;
  char *prog_name=argv[0];
  int opt; // to get the option
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "H:P:nhw:cpet:Ii:Ws:l:rRS")) != -1)
    {
      switch (opt)
	{
	case  's':
	  {
	    window_size_ms=atof(optarg);
	    break;
	  }
	case  'l':
	  {
	    sliding_ms=atof(optarg);
	    break;
	  }

	case  'w':
	  {
	    res_samples_per_whd_sample=atoi(optarg);
	    break;
	  }
	case  'W':
	  {
	    with_W_opt=true;
	    break;
	  }

	case  'P':
	  {
	    px_per_cm=atof(optarg);
	    break;
	  }
	case 'c':
	  {
	    with_c_opt=true;
	    break;
	  }
	case 'p':
	  {
	    with_p_opt=true;
	    break;
	  }
	case 'e':
	  {
	    with_e_opt=true;
	    break;
	  }
	case 'n':
	  {
	    with_n_opt=true;
	    break;
	  }
	case 't':
	  {
	    with_t_opt=true;
	    trial_file_name=optarg;
	    break;
	  }
	case 'h':
	  {
	    with_h_opt=true;
	    break;
	  }
	case 'I':
	  {
	    with_I_opt=true;
	    break;
	  }
	case 'i':
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
	  }
	case 'H':
	  {
	    with_H_opt=true;
	    head_turns_file_name=optarg;
	    break;
	  }
	case 'r':
	  {
	    with_r_opt=true;
	    break;
	  }
	case 'R':
	  {
	    with_R_opt=true;
	    break;
	  }
	case 'S':
	  {
	    with_S_opt=true;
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
      cerr << prog_name
	   << "res.file clu.file whd.file cells.file iRate_file.names.file res_sampling_rate quantile.iRate.threshold\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu jc24-1404-0405.whd jc24-1404-0405.hd_cells jc24-1404-0405.iRate_names 20000 95" << '\n';
      cerr <<"The time in iRate.file is assumed to be in res values\n";
      cerr <<"option -w, set res_samples_per_whl_sample\n";
      cerr <<"option -c, will print the spike-triggered crosscorrelation histo\n";
      cerr <<"option -p, will print phase of the neurons in the network\n";
      cerr <<"option -e, will print the hiRate events of the network\n";
      cerr <<"option -t, will add trial number to most outputs\n";
      cerr <<"option -h, will print trial trial_time_sec hd\n";
      cerr <<"option -I, will output the iRate of cells per trials\n";
      cerr <<"option -n, will output the phase and neighbor of the clu in the network (clu phase neighbor_c neighbor_cc\n";
      cerr <<"option -n, will analyse network-world angle and path in sliding time windows\n";
      cerr <<"option -s, give the window size in ms\n";
      cerr <<"option -l, give the step of the window in ms\n";
      cerr <<"option -P, set pixels per cm\n";
      cerr <<"option -H, print crosscorrelation between head turns and network angle\n";
      cerr <<"option -r, will rescue the tuning curve of hd cells by rotating hd data using the network-world angle, and print the tuning curves\n";
      cerr <<"option -R, will do like -r but without changing the hd data. To be used as control condition\n";
      cerr <<"option -S, will print status of the tuning curves after rescue\n";
      cerr << '\n';
      cerr << "output:\n\n";
      cerr << "you gave " << non_opt_arguments << " arguments but it needs " << num_arg_needed << "\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
	return (1);
    }


  // get the required, non-option arguments
  string res_file_name = argv[optind];
  string clu_file_name = argv[optind+1];
  string whd_file_name = argv[optind+2];
  string cell_file_name = argv[optind+3];
  string iRate_file_name = argv[optind+4];
  int res_sampling_rate;
  double quantile_threshold;
  sscanf(argv[optind+5], "%d", &res_sampling_rate);
  sscanf(argv[optind+6], "%lf", &quantile_threshold);

  int* res;
  int res_lines;
  int* clu;
  int clu_lines;
  double* whd;
  int whd_lines;
  int num_columns_whd;
  double* xwhd;
  double * ywhd;
  int* cells;
  int cell_lines;
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int interval_lines;
  int* start_trial;
  int* end_trial;
  int trial_lines;

  int num_bins_cross;
  int num_bins;

  double* linear_speed;
  double* angular_speed;
  int look_back_max =4; // for linear_speed in whl file
  int look_ahead_max =4; // for linear_speed in whl file
  int start_whd_index,end_whd_index;
  int path_whd_lines;
  int start,end;

  string* iRate_file_names; // to read the iRate files
  int iRate_file_lines; // number of files to upload
  double* all_iRate; // store all iRate vector
  double* one_iRate; // for one individual vector
  int iRate_lines; // for the individual vectors
  int* all_iRate_time;
  int* one_iRate_time;
  double* iRate_threshold;
  double* iRate_sorted;
  int index_threshold;


  int** pp_hiRate_start_index;
  int** pp_hiRate_peak_index;
  int** pp_hiRate_end_index;
  int** pp_hiRate_event_length;
  int** pp_hiRate_peak_res;
  double** pp_hiRate_peak;
  int* num_hiRate;
  int event_index;
  int ei1;
  double* double_ptr;
  int num_hiRate_network;
  int num_hiRate_network_cp;
  hiRate_event* hiRate_network;
  hiRate_event* hiRate_network_cp;
  int* res_hiRate;

  double* x_event;
  double* y_event;
  double* hd_event;

  
  int pair_lines;  
  int* pair1;
  int* pair2;
  int target_cell1;
  int target_cell2;
  
  double* all_occ_histo;
  double* all_hd_histo;
  double* one_hd_histo;
  double* hd_spike;
  double* occ_histo=NULL;
  double* rate_histo=NULL;
  int* num_valid_spikes;
  double ms_per_sample = (double)res_samples_per_whd_sample/((double)res_sampling_rate/1000); 
  double* whd_adjust=NULL;
  int* neuron_phase;
  int* next_clu_clockwise;
  int* next_clu_counterclockwise;

  time_window* tw;
  int window_size_res = (window_size_ms/1000)*res_sampling_rate;
  int sliding_res=(sliding_ms/1000)*res_sampling_rate;
  int num_windows;
  int start_window, end_window;
  double* tw_time;
  double* tw_network;


 
  int ht_lines; // head turns
  int* ht_no=NULL;
  char* ht_type=NULL;
  double* ht_amplitude=NULL;
  int* ht_whl_index=NULL;
  int* ht_res_index=NULL;

  if(with_R_opt==true&&with_r_opt==false)
    {
      cerr << prog_name << ", -R can only be used with -r\n";
      return (1);
    }

  if (res_sampling_rate<10)
    {
      cerr << prog_name << ", res_sampling_rate is below 10 Hz\n";
      cerr << "res_sampling_rate: " << res_sampling_rate << '\n';
      return (1);
    }

  if (quantile_threshold<=0|| quantile_threshold >= 100)
    {
      cerr << prog_name << ", quantile_threshold should be between 0 and 100\n";
      cerr << "quantile_threshold: " << quantile_threshold << '\n';
      return (1);
    }
  if (res_samples_per_whd_sample<10 || res_samples_per_whd_sample>2000)
    {
      cerr << prog_name << ", res_samples_per_whd_sample is not between 10 and 2000\n";
      cerr << "res_samples_per_whd_sample: " << res_samples_per_whd_sample << '\n';
      return(1);
    }
  if (degrees_per_bin < 1)
    { 
      cerr <<prog_name <<": degrees_per_bin should be an integer larger than 1\n";
      return(1);
    }
  if(min_isi_ms>max_isi_ms)
    {
      cerr << prog_name << ": min_isi_ms should be smaller than max_isi_ms\n";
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
  if(! read_clu_file(prog_name, clu_file_name, clu, clu_lines, cell_lines))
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
  ///////////////////////////////////////////////////////////
  //////////////// read the whd file, three columns /////////
  ///////////////////////////////////////////////////////////
  if(! file_length(prog_name,whd_file_name, whd_lines))
    {
      delete[] res;
      delete[] clu;
      return 1;
    }
  // check if the file has one or 3 columns
  file_num_columns(prog_name,whd_file_name, num_columns_whd);
  if (num_columns_whd != 3)
    {
      cerr << prog_name << ": whd needs to be 3 columns\n";
      cerr << "now it has " << num_columns_whd << '\n';
      delete[] res;
      delete[] clu;
      return 1;
    }
  whd = new double[whd_lines];
  xwhd = new double[whd_lines];
  ywhd = new double[whd_lines];

  if(! read_three_columns_file(prog_name, whd_file_name, xwhd,ywhd,whd, whd_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] whd;
      delete[] xwhd;
      delete[] ywhd;
      return 1;
    }
  
  // check that values are -1 or between 0 and 360, there should be no 360
  for (int i = 0; i < whd_lines; i++)
    {
      if (whd[i] != -1 && (whd[i] < 0 || whd[i] >= 360))
	{
	  if (whd[i]!=360)
	    {
	      cerr << prog_name << ": values in " << whd_file_name
		   << " should be -1 or between 0 and 360 \n"
		   << "value " << whd[i] << " set to -1\n";
	      whd[i]=-1;
	    }
	  else
	    {
	      whd[i]=0; // 360 = 0, but we need 0 for array
	    }
	}
    }

  smooth_double_gaussian_degrees(prog_name,whd, whd_lines,smooth_hd_whd_sd,-1.0);
  
  ////////////////////////////////////////////////////////////
  //////////////// read the cell list file if needed//////////
  ////////////////////////////////////////////////////////////
  if(! file_length(prog_name,cell_file_name, cell_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] whd;
      delete[] xwhd;
      delete[] ywhd;
      return 1;
    }
  cells = new  int[cell_lines];
  if(! read_one_column_file(prog_name, cell_file_name, cells, cell_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] whd;
      delete[] xwhd;
      delete[] ywhd;
      delete[] cells;
      return 1;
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
	  delete[] whd;
	  delete[] xwhd;
	  delete[] ywhd;
	  delete[] cells;
	  return 1;
	}
      // get the data in the array res_data
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] whd;
	  delete[] xwhd;
	  delete[] ywhd;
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

  





   /////////////////////////////////////////////////
  //////////////// read the trial file//////////
  /////////////////////////////////////////////////
  if(with_t_opt==true)
    {
      if(! file_length(prog_name,trial_file_name, trial_lines))
	{

	  delete[] res;
	  delete[] clu;
	  delete[] whd;
	  delete[] xwhd;
	  delete[] ywhd;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  return 1;
	}
      // get the data in the array res_data
      start_trial = new  int[trial_lines];
      end_trial = new int [trial_lines];
      if(! read_two_columns_file(prog_name, trial_file_name, start_trial, end_trial, trial_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] whd;
	  delete[] xwhd;
	  delete[] ywhd;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] start_trial;
	  delete[] end_trial;
	  return 1;
	}
    }
  else // if the option trial was not given, make an trial covering all session
    {
      trial_lines=1;
      start_trial = new  int[trial_lines];
      end_trial = new int [trial_lines];
      start_trial[0]= 0;
      end_trial[0] = res[res_lines-1] + 1; // get the largest res value and add 1 to analys all spikes
    }

  

  /////////////////////////////////////////////////
  //////////////// read the iRate file names file////
  /////////////////////////////////////////////////
  if(!file_length(prog_name,iRate_file_name,iRate_file_lines))
    {
      
      delete[] res;
      delete[] clu;
      delete[] whd;
      delete[] xwhd;
      delete[] ywhd;
      delete[] cells;
      delete[] start_interval;
      delete[] end_interval;
      return 1;
    }
  // get the data in the array res_data
  iRate_file_names = new string[iRate_file_lines];
  if(! read_one_column_file(prog_name, iRate_file_name, iRate_file_names, iRate_file_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] whd;
      delete[] xwhd;
      delete[] ywhd;
      delete[] cells;
      delete[] start_interval;
      delete[] end_interval;
      delete[] iRate_file_names;
      return 1;
    }
  if(iRate_file_lines!=cell_lines)
    {
      cerr << prog_name << ": the number of iRate files is not equal to the number of cells\n";
      delete[] res;
      delete[] clu;
      delete[] whd;
      delete[] xwhd;
      delete[] ywhd;
      delete[] cells;
      delete[] start_interval;
      delete[] end_interval;
      delete[] iRate_file_names;
      return 1;
    }


  //////////////////////////////
  ////////load iRate vectors  ////
  //////////////////////////////

  // check length of first file
  if(!file_length(prog_name,iRate_file_names[0],iRate_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] whd;
      delete[] xwhd;
      delete[] ywhd;
      delete[] cells;
      delete[] start_interval;
      delete[] end_interval;
      delete[] iRate_file_names;
      return 1;
    }

  all_iRate= new double [iRate_lines*cell_lines];
  all_iRate_time = new int [iRate_lines*cell_lines];
  
  for(int i = 0; i < iRate_file_lines;i++)
    {
      int len;
      if(!file_length(prog_name,iRate_file_names[i],len))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] whd;
	  delete[] xwhd;
	  delete[] ywhd;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] iRate_file_names;
	  delete[] all_iRate;
	  return 1;
	}
      if(len!=iRate_lines)
	{
	  cerr << prog_name << ": the lenght of this iRate files is not all equal\n";
	  delete[] res;
	  delete[] clu;
	  delete[] whd;
	  delete[] xwhd;
	  delete[] ywhd;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] iRate_file_names;
	  delete[] all_iRate;
	  return 1; 
	}
      one_iRate=all_iRate+(iRate_lines*i);
      one_iRate_time=all_iRate_time+(iRate_lines*i);
      if(!read_two_columns_file(prog_name,iRate_file_names[i],one_iRate_time,one_iRate,len))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] whd;
	  delete[] xwhd;
	  delete[] ywhd;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] iRate_file_names;
	  delete[] all_iRate;
	  delete[] all_iRate_time;
	  return 1;
	}
    }

  if(with_H_opt) // read head turns file
    {
      if(!file_length(prog_name,head_turns_file_name,ht_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] whd;
	  delete[] xwhd;
	  delete[] ywhd;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] iRate_file_names;
	  delete[] all_iRate;
	  delete[] all_iRate_time;
	  return 1;
	}  
      ht_no = new int[ht_lines];
      ht_type = new char[ht_lines];
      ht_amplitude = new double [ht_lines];
      ht_whl_index = new int [ht_lines];
      ht_res_index = new int [ht_lines];
      
      if(!read_five_columns_file(prog_name,head_turns_file_name,ht_no,ht_type,ht_amplitude,ht_whl_index,ht_res_index,ht_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] whd;
	  delete[] xwhd;
	  delete[] ywhd;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] iRate_file_names;
	  delete[] all_iRate;
	  delete[] all_iRate_time;
	  delete[] ht_no;
	  delete[] ht_type;
	  delete[] ht_amplitude;
	  delete[] ht_whl_index;
	  delete[] ht_res_index;
	  return 1;
	}
    }
  
 
  if (range%degrees_per_bin!=0)
    {
      cerr << prog_name << ": "<< range << "/" << degrees_per_bin << " is not an integer\n";
      while(range%degrees_per_bin!=0)
	{degrees_per_bin++;}
      cerr << "deg_per_bin adjusted to "<< degrees_per_bin << '\n'; 
    }
  num_bins_cross=range/degrees_per_bin;


  
  /////////////////////////////////////////////////////////////////
  ///// calculate the spike-triggered cross histo firing rate /////
  /////////////////////////////////////////////////////////////////
  pair_lines=cell_lines-1; // only clu 1 vs other
  pair1= new int[pair_lines];
  pair2= new int[pair_lines];
  for(int i = 0; i < pair_lines; i++)
    {
      pair1[i]=cells[0];
      pair2[i]=cells[i+1];
    }
  all_occ_histo = new double[num_bins_cross*pair_lines];
  all_hd_histo = new double[num_bins_cross*pair_lines];
  hd_spike = new double[res_lines];
  num_valid_spikes = new int[pair_lines];
  
  create_hd_cross_firing_histo_spike_triggered(prog_name,num_bins_cross, degrees_per_bin,
					       pair1,pair2,pair_lines,
					       whd, whd_lines,
					       res, clu, res_lines, 
					       hd_spike, 
					       num_valid_spikes,
					       start_interval, end_interval, interval_lines, 
					       all_occ_histo, all_hd_histo, 
					       ms_per_sample, res_samples_per_whd_sample, smooth_crosscorrelation_hd, min_isi_ms, max_isi_ms,res_sampling_rate);
  


  /////////////////////////////////////////////////////
  ///// set the phase of each cell in the network /////
  /////////////////////////////////////////////////////
  neuron_phase= new int[cell_lines];
  for(int i = 0; i < cell_lines; i++)
    {
      if(i==0)
	neuron_phase[i]=0;
      else
	{
	  one_hd_histo=all_hd_histo+(num_bins_cross*(i-1));
	  find_max(num_bins_cross,one_hd_histo,neuron_phase[i]);
	  neuron_phase[i]=(neuron_phase[i]*degrees_per_bin)-180;
	  if(neuron_phase[i]<0)
	    neuron_phase[i]=neuron_phase[i]+360;
	}
    }


  /////////////////////////////////////////////////////////
  //// set the next clu clockwise and counterclockwise ////
  //// in the network                                  ////
  /////////////////////////////////////////////////////////
  next_clu_clockwise = new int[cell_lines];
  next_clu_counterclockwise = new int[cell_lines];
  for(int i = 0; i < cell_lines; i++)
    {
      next_clu_clockwise[i]=-1;
      next_clu_counterclockwise[i]=-1;
    }

  int diff_c, diff_cc;
  int min_diff_c, min_diff_cc;
  for(int i = 0; i < cell_lines; i++) // x1
    {
      min_diff_c=360;
      min_diff_cc=360;
      for(int j = 0; j < cell_lines;j++) // x2
	{
	  if(i!=j) // don't calculate distance from one cell to itself
	    {
	      if(neuron_phase[i]<neuron_phase[j])
		{
		  diff_c=neuron_phase[j]-neuron_phase[i];
		  diff_cc=360-diff_c;
		}
	      else
		{
		  diff_cc=neuron_phase[i]-neuron_phase[j];
		  diff_c=360-diff_cc;
		}
		  
	      if(diff_c<min_diff_c)
		{
		  next_clu_clockwise[i]=cells[j];
		  min_diff_c=diff_c;
		}
	      if(diff_cc<min_diff_cc)
		{
		  next_clu_counterclockwise[i]=cells[j];
		  min_diff_cc=diff_cc;
		}
	    }
	}
    }
  

  ///////////////////////////////////////////////
  /// find the iRate threshold of each neuron ///
  ///////////////////////////////////////////////
  iRate_threshold= new double [cell_lines];
  iRate_sorted= new double[iRate_lines];
  index_threshold=(int)(iRate_lines*(quantile_threshold/100));

  for(int k = 0; k < cell_lines; k++) 
    {
      one_iRate=all_iRate+(iRate_lines*k);
      for(int i=0; i < iRate_lines; i++)
	iRate_sorted[i]=one_iRate[i];

      qsort(iRate_sorted, iRate_lines, sizeof(one_iRate[0]), cmp);
      iRate_threshold[k]=iRate_sorted[index_threshold];
    }	

  ///////////////////////////////////////////////////
  /// get the number of 95-iRate events per cell  ///
  ///////////////////////////////////////////////////
  pp_hiRate_start_index = new int*[cell_lines];
  pp_hiRate_peak_index = new int*[cell_lines];
  pp_hiRate_end_index = new int*[cell_lines];
  pp_hiRate_event_length = new int*[cell_lines];
  pp_hiRate_peak_res = new int*[cell_lines];
  pp_hiRate_peak = new double*[cell_lines];
  num_hiRate = new int[cell_lines];
  for(int k = 0; k < cell_lines; k++) 
   {
     one_iRate=all_iRate+(iRate_lines*k);
     num_hiRate[k]=0;
     event_index=0;
     // get the number of events
     for(int i=0; i<iRate_lines;i++)
       {
	 // find a pixel above the threshold
	 if(one_iRate[i]>iRate_threshold[k])
	   {
	     // look forward until it goes below threshold or arrives at the end
	     ei1=i;
	     // if next bin is part of event, add the bin
	     while(ei1+1<iRate_lines && one_iRate[ei1+1]>iRate_threshold[k])
	       {
		 ei1++;
	       }
	     num_hiRate[k]++;
	     i=ei1;
	   }
       }
     // allocate the memory for this cell
     pp_hiRate_start_index[k] = new int[num_hiRate[k]];
     pp_hiRate_peak_index[k] = new int[num_hiRate[k]];
     pp_hiRate_end_index[k] = new int[num_hiRate[k]];
     pp_hiRate_event_length[k] = new int[num_hiRate[k]];
     pp_hiRate_peak_res[k] = new int[num_hiRate[k]];
     pp_hiRate_peak[k] = new double[num_hiRate[k]];
   }
  ////////////////////////////////////////////
  /// detect the 95-iRate events per cell  ///
  ////////////////////////////////////////////
  for(int k = 0; k < cell_lines; k++) 
    {
      one_iRate=all_iRate+(iRate_lines*k);
      one_iRate_time=all_iRate_time+(iRate_lines*k);
      event_index=0;
      // get the events
      for(int i=0; i<iRate_lines;i++)
	{
	  // find a pixel above the threshold
	  if(one_iRate[i]>iRate_threshold[k])
	    {
	      // look forward until it goes below threshold or arrives at the end
	      pp_hiRate_start_index[k][event_index]=i;
	      pp_hiRate_end_index[k][event_index]=i;
	      // if next bin is part of event, add the bin
	      while(pp_hiRate_end_index[k][event_index]+1<iRate_lines && one_iRate[pp_hiRate_end_index[k][event_index]+1]>iRate_threshold[k])
		{
		  pp_hiRate_end_index[k][event_index]++;
		}
	       pp_hiRate_event_length[k][event_index]=pp_hiRate_end_index[k][event_index]-pp_hiRate_start_index[k][event_index]+1;
	      double_ptr=one_iRate+i;
	      pp_hiRate_peak_index[k][event_index]=find_max_index(pp_hiRate_event_length[k][event_index],double_ptr)+i;
	      pp_hiRate_peak[k][event_index]=one_iRate[pp_hiRate_peak_index[k][event_index]];
	      pp_hiRate_peak_res[k][event_index]=one_iRate_time[pp_hiRate_peak_index[k][event_index]];
	      i=pp_hiRate_end_index[k][event_index];
	      event_index++;
	    }
	}
    }
  
  ///////////////////////////////////////////////////
  /// get a single list of all 95-iRate events   ////
  /// sorted according to the pp_hiRate_peak_res ////
  ///////////////////////////////////////////////////
  num_hiRate_network=0;
  for(int k = 0; k < cell_lines; k++) 
    {
      num_hiRate_network=num_hiRate_network+num_hiRate[k];
    }
  hiRate_network = new hiRate_event[num_hiRate_network];
  event_index=0;
  for(int k = 0; k < cell_lines; k++) 
    {
      for(int i = 0; i < num_hiRate[k];i++)
	{
	  hiRate_network[event_index].start_index=pp_hiRate_start_index[k][i];
	  hiRate_network[event_index].peak_index=pp_hiRate_peak_index[k][i];
	  hiRate_network[event_index].end_index=pp_hiRate_end_index[k][i];
	  hiRate_network[event_index].event_length=pp_hiRate_event_length[k][i];
	  hiRate_network[event_index].peak_res=pp_hiRate_peak_res[k][i];
	  hiRate_network[event_index].iRate_peak=pp_hiRate_peak[k][i];
	  hiRate_network[event_index].clu=cells[k];
	  hiRate_network[event_index].phase=neuron_phase[k];
	  event_index++;
	}
    }
  qsort(hiRate_network, num_hiRate_network, sizeof(hiRate_network[0]), cmp_hiRate);
  for(int k = 0; k < cell_lines; k++) 
    {
      delete[] pp_hiRate_start_index[k];
      delete[] pp_hiRate_peak_index[k];
      delete[] pp_hiRate_end_index[k];
      delete[] pp_hiRate_event_length[k];
      delete[] pp_hiRate_peak_res[k];
      delete[] pp_hiRate_peak[k];
    }
  delete[] pp_hiRate_start_index;
  delete[] pp_hiRate_peak_index;
  delete[] pp_hiRate_end_index;
  delete[] pp_hiRate_event_length;
  delete[] pp_hiRate_peak_res;
  delete[] pp_hiRate_peak;

  
  ////////////////////////////////////////////
  /// get the head direction and position ////
  /// of all hiRate_network event         ////
  ////////////////////////////////////////////

  res_hiRate = new int[num_hiRate_network];
  x_event = new double[num_hiRate_network];
  y_event = new double[num_hiRate_network];
  hd_event = new double[num_hiRate_network];
  
  // from the sturcture to an array
  for(int i = 0; i < num_hiRate_network;i++)
    res_hiRate[i]=hiRate_network[i].peak_res;
  
  // get fake intervals to call the function
  int int_lines=1;
  int* si;
  int* ei;
  si=new int[int_lines];
  ei=new int[int_lines];
  si[0]= 0;
  ei[0]=res_hiRate[num_hiRate_network-1]+1; // get the largest res value and add 1 to analys all events
  spike_position(prog_name,
		 xwhd,
		 ywhd,
		 whd_lines,
		 res_hiRate,
		 num_hiRate_network,
		 x_event,
		 y_event,
		 res_samples_per_whd_sample,
		 start_interval,
		 end_interval,
		 interval_lines);
  delete[] si;
  delete[] ei;
  spike_head_direction(prog_name,
		       whd,
		       whd_lines,
		       res_hiRate,
		       num_hiRate_network,
		       hd_event,
		       res_samples_per_whd_sample);
  
  // move the position data to the event structure
  for(int i = 0; i < num_hiRate_network;i++)
    {
      hiRate_network[i].x=x_event[i];
      hiRate_network[i].y=y_event[i];
      hiRate_network[i].hd=hd_event[i];
    }
  delete[] x_event;
  delete[] y_event;
  delete[] hd_event;
  
  /////////////////////////////
  /// network-world angle  ////
  /////////////////////////////
  for(int i = 0; i < num_hiRate_network;i++)
    {
      if(hiRate_network[i].hd!=-1.0)
	{
	  hiRate_network[i].network_world_angle= hiRate_network[i].hd-hiRate_network[i].phase;
	  if(hiRate_network[i].network_world_angle<0)
	    hiRate_network[i].network_world_angle=hiRate_network[i].network_world_angle+360;
	}
      else
	{
	  hiRate_network[i].network_world_angle=-1.0;
	}
    }

  ////////////////////////////////////////////
  ///// get the trial no and trial time  /////
  ///// for each iRate-95 event          /////
  ////////////////////////////////////////////
  for(int i = 0; i < num_hiRate_network;i++)
    {
      hiRate_network[i].trial_no=-1;
      hiRate_network[i].trial_time_sec=-1.0;
    }
  for(int i = 0; i < num_hiRate_network;i++)
    {
      for(int j = 0; j < trial_lines;j++)
	{
	  if(hiRate_network[i].peak_res>=start_trial[j]&&hiRate_network[i].peak_res<end_trial[j])
	    {
	      hiRate_network[i].trial_no=j+1;
	      hiRate_network[i].trial_time_sec=(hiRate_network[i].peak_res-start_trial[j])/(double)res_sampling_rate;
	      j=trial_lines;
	    }
	}
    }
  
  //////////////////////////////////////////////////////////////////////
  /// always get the smallest possible change of network-world angle ///
  /// network angle linear /////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////
  event_index=0;
  for(int i =0; i < num_hiRate_network;i++)
    hiRate_network[i].network_world_angle_linear=hiRate_network[i].network_world_angle;
  double previous_angle;
  for(int i = 0; i < trial_lines;i++)
    {
      event_index=0;
      for(int j=0;j< num_hiRate_network;j++)
	{
	  if(hiRate_network[j].trial_no==i+1) //right trial
	    {
	      if(hiRate_network[j].hd!=-1.0)
		{
		  if(event_index==0)
		    {
		      previous_angle=hiRate_network[j].network_world_angle_linear;
		      event_index++;
		    }
		  else
		    { // we have valid previous angle
		      while(previous_angle-hiRate_network[j].network_world_angle_linear<-180)
			hiRate_network[j].network_world_angle_linear=hiRate_network[j].network_world_angle_linear-360;
		      while(previous_angle-hiRate_network[j].network_world_angle_linear>180)
			hiRate_network[j].network_world_angle_linear=hiRate_network[j].network_world_angle_linear+360;

		      previous_angle=hiRate_network[j].network_world_angle_linear;
		    }
		}
	    }
	}
    }

  ///////////////////////////////////////////////////////////////
  /// calculate the drift between subsequent nwa_linear ////////
  //////////////////////////////////////////////////////////////
  event_index=0;
  for(int i =0; i < num_hiRate_network;i++)
      hiRate_network[i].drift=-1.0;

  for(int i = 0; i < trial_lines;i++)
    {
      event_index=0;
      for(int j=0;j< num_hiRate_network;j++)
	{
	  if(hiRate_network[j].trial_no==i+1) //right trial
	    {
	      if(hiRate_network[j].network_world_angle_linear!=-1.0)
		{
		  if(event_index==0)
		    {
		      previous_angle=hiRate_network[j].network_world_angle_linear;
		      event_index++;
		    }
		  else
		    {
		      hiRate_network[j].drift=hiRate_network[j].network_world_angle_linear-previous_angle;
		      previous_angle=hiRate_network[j].network_world_angle_linear;
		    }
		}
	    }
	}
    }

  //////////////////////////////////////////////////////////////////////////
  //// calculate the cluster that was active previously for each hiRate ////
  //// and check for jump to non-adjacent neurons in the network        ////
  //////////////////////////////////////////////////////////////////////////
  for(int i = 0; i < num_hiRate_network; i++)
    {
      if(i==0)
	{
	hiRate_network[i].pre_clu=-1;
	hiRate_network[i].jump=0;
	}
      else
	{
	  hiRate_network[i].pre_clu=hiRate_network[i-1].clu;

	  if(hiRate_network[i].pre_clu==hiRate_network[i].clu)
	    {
	      hiRate_network[i].jump=0;
	    }
	  else
	    {
	      // find if this is a jump in the network
	      for(int j =0; j< cell_lines;j++)
		{
		  if(cells[j]==hiRate_network[i].clu)
		    {
		      if(hiRate_network[i].pre_clu==next_clu_clockwise[j] || 
			 hiRate_network[i].pre_clu==next_clu_counterclockwise[j])
			{
			  hiRate_network[i].jump=0;
			}
		      else
			{
			  hiRate_network[i].jump=1;
			}
		    }
		}
	    }
	}
    }
  
  ////////////////////////////////////////////////////////////
  /// calculate the characteristics of the path leading to ///
  /// each hiRate event                                    ///
  /// from previous hiRate to the current                  ///
  ////////////////////////////////////////////////////////////

  // smooth the x and y, hd was already smoothed above
  smooth_double_gaussian(prog_name,
			 xwhd,
			 whd_lines,
			 smooth_xy_whd_sd,
			 -1);
  smooth_double_gaussian(prog_name,
			 ywhd,
			 whd_lines,
			 smooth_xy_whd_sd,
			 -1);
  
  // get angular and linear speed
  linear_speed = new double [whd_lines];
  speed_from_whl(xwhd,
		 ywhd,
		 linear_speed,
		 whd_lines,
		 look_back_max,
		 look_ahead_max,
		 px_per_cm,
		 res_sampling_rate,
		 res_samples_per_whd_sample);
  smooth_double_gaussian(prog_name,
			 linear_speed,
			 whd_lines,
			 smooth_linear_speed_sd,
			 -1);
  // get the angular speed
  angular_speed = new double [whd_lines];
  angular_velocity_from_whd(whd,
			    angular_speed,
			    whd_lines,
			    look_back_max,
			    look_ahead_max,
			    res_sampling_rate,
			    res_samples_per_whd_sample);
  smooth_double_gaussian(prog_name,
			 angular_speed,
			 whd_lines,
			 smooth_angular_speed_sd,
			 -1);
  
  // we don't have valid data for the first one  
  hiRate_network[0].path_duration_ms=-1;
  hiRate_network[0].path_distance_cm=-1;
  hiRate_network[0].mean_linear_velocity=-1;
  hiRate_network[0].median_linear_velocity=-1;  
  hiRate_network[0].angular_distance=-1;
  hiRate_network[0].mean_angular_velocity=-1;
  hiRate_network[0].median_angular_velocity=-1;
  hiRate_network[0].sum_angular_mvt=-1;
   

  // get the path characteristics for each hiRate event
  for(int i = 1; i < num_hiRate_network; i++)
    {
      start=hiRate_network[i-1].peak_res;
      end=hiRate_network[i].peak_res;
      
      hiRate_network[i].path_duration_ms=(double)(end-start)/(double)res_sampling_rate*1000;
      start_whd_index=(start/res_samples_per_whd_sample)-1;
      if(start_whd_index<0)
	start_whd_index=0;
      end_whd_index=(end/res_samples_per_whd_sample)-1;
      if(end_whd_index>=whd_lines)
	{
	  cerr << prog_name << ": end_index>=whd_lines\n";
	  return 1;
       }
      path_whd_lines=end_whd_index-start_whd_index;
      
      // linear
      double_ptr=linear_speed+start_whd_index; // use a pointer to access the path data
      hiRate_network[i].mean_linear_velocity=mean(path_whd_lines, double_ptr,-1.0);
      if(hiRate_network[i].mean_linear_velocity==-1.0)
	{
	  hiRate_network[i].path_distance_cm=-1.0;
	  hiRate_network[i].median_linear_velocity=-1.0;
	}
      else
	{
	  hiRate_network[i].path_distance_cm=hiRate_network[i].mean_linear_velocity*(hiRate_network[i].path_duration_ms/1000);
	  hiRate_network[i].median_linear_velocity=median(path_whd_lines,double_ptr,-1.0);
	}
      // angular
      double_ptr=angular_speed+start_whd_index; // use a pointer to access the path data
      hiRate_network[i].mean_angular_velocity=mean(path_whd_lines,double_ptr,-1.0);
      if(hiRate_network[i].mean_angular_velocity==-1.0)
	{
	  hiRate_network[i].angular_distance=-1.0;
	  hiRate_network[i].median_angular_velocity=-1.0;
	}
      else
	{
	  hiRate_network[i].angular_distance=hiRate_network[i].mean_angular_velocity*(hiRate_network[i].path_duration_ms/1000);
	  hiRate_network[i].median_angular_velocity=median(path_whd_lines,double_ptr,-1.0);
	}
      double_ptr=whd+start_whd_index; // use a pointer to access the path data
      hiRate_network[i].sum_angular_mvt=sum_angular_mvt(prog_name,double_ptr,path_whd_lines,-1.0); 
    }








  //////////////////////
  //////////////////////
  //////////////////////
  /// output section ///
  //////////////////////
  //////////////////////
  //////////////////////


  ////////////////////////////////////////////////////////////////////////////////////
  //// get a crosscorrelation between detected head turns and network orientation ////
  ////////////////////////////////////////////////////////////////////////////////////
  if(with_H_opt)
    {
      int ht_window_size_ms=4000;
      int ht_window_size_res=(ht_window_size_ms/1000)*res_sampling_rate;
      int min_diff=0-ht_window_size_res/2;
      int max_diff=ht_window_size_res/2;
      int res_diff;
      double ms_diff;
      // print single events that falls around the detected head turns, use 2 sec on each side
      for(int i = 0; i < ht_lines; i++)
	{
	  for(int j =0; j < num_hiRate_network;j++)
	    {
	      res_diff=hiRate_network[j].peak_res-ht_res_index[i];
	      if(res_diff>min_diff&&res_diff<max_diff)
		{
		  ms_diff=(double)res_diff*1000.0/(double)res_sampling_rate;
		  cout << ht_no[i] << " "
		       << ht_type[i] << " " 
		       << ht_amplitude[i] << " "
		       << ht_res_index[i] << " " 
		       << hiRate_network[j].peak_res << " "
		       << ms_diff << " "
		       << hiRate_network[j].hd << " "
		       << hiRate_network[j].network_world_angle_linear << " "
		       << hiRate_network[j].drift << " "
		       << hiRate_network[j].trial_no << " "
		       << hiRate_network[j].trial_time_sec  << "\n";
		}
	    }
	}
      delete[] ht_no;
      delete[] ht_type;
      delete[] ht_amplitude;
      delete[] ht_whl_index;
      delete[] ht_res_index;
    }

  if(with_r_opt)
    {

      int swhd_index;
      int ewhd_index;
      double nwa;
      whd_adjust= new double[whd_lines];
      num_bins=360/degrees_per_bin;
      occ_histo = new double[num_bins];
      rate_histo = new double[num_bins];
      hiRate_network_cp = new hiRate_event[num_hiRate_network];
     
      // for each cell, 
      for(int i = 0; i < cell_lines; i++)
	{

	  for(int j = 0; j < whd_lines;j++)
	    whd_adjust[j]=whd[j];

	  // get hiRate_network events that do not include the cell of interest
	  num_hiRate_network_cp=0;
	  for(int j = 0; j < num_hiRate_network;j++)
	    {
	      if(hiRate_network[j].clu!=cells[i])
		{
		  hiRate_network_cp[num_hiRate_network_cp]=hiRate_network[j];
		  num_hiRate_network_cp++;
		}
	    }

	  if(with_R_opt==false)
	    {
	      // mess up the whl file
	      for(int j =0; j < num_hiRate_network_cp-1;j++) // no treatment after the last one
		{ 
		  if(hiRate_network_cp[j].clu!=cells[i])
		    {
		      swhd_index=(hiRate_network_cp[j].peak_res/res_samples_per_whd_sample)-1; // minus 1 because whl[0] is sample 400 for historical reason
		      ewhd_index=(hiRate_network_cp[j+1].peak_res/res_samples_per_whd_sample)-1;
		      nwa=hiRate_network_cp[j].network_world_angle;
		      for(int k = swhd_index;k<ewhd_index;k++)
			{
			  if(whd_adjust[k]!=-1.0&&nwa!=-1.0)
			    whd_adjust[k]=(whd_adjust[k]-nwa);
			  if(whd_adjust[k]<0)
			    whd_adjust[k]=whd_adjust[k]+360;
			}
		    }
 		}
	    }
	  // set the spike hd
	  spike_head_direction(prog_name,
			       whd_adjust,
			       whd_lines,
			       res,
			       res_lines,
			       hd_spike,
			       res_samples_per_whd_sample,
			       start_interval,
			       end_interval,
			       interval_lines);
 	  
	  
	  // calculate the occupancy histogram
	  occupancy_histogram(num_bins,
			      degrees_per_bin,
			      whd_adjust,
			      whd_lines,
			      occ_histo,
			      ms_per_sample,
			      start_interval,
			      end_interval,
			      interval_lines,
			      res_samples_per_whd_sample,
			      1);
	  smooth_double_gaussian_circular(prog_name,occ_histo,num_bins,smooth_occ_histo,-1);
	  // create the rate histogram
	  create_place_field_linear(num_bins,
				    degrees_per_bin, 
				    hd_spike, 
				    clu,
				    res_lines,
				    cells[i],
				    occ_histo,
				    rate_histo,
				    1);
	  smooth_double_gaussian_circular(prog_name,rate_histo,num_bins,smooth_occ_histo,-1);
      
	  
	  if(with_S_opt)
	    {// print the stats 
	      double peak_rate;
	      double num_valid_spikes;
	      double mean_direction;
	      double mean_vector_length;
	      double rayleigh_p;

	      num_valid_spikes=num_valid_spikes_for_cell(prog_name, hd_spike, clu,res_lines,cells[i],-1.0);
	      peak_rate=find_max(num_bins,rate_histo);
	      circ_stats_firing_rate_histogram(prog_name,
					       rate_histo,
					       num_bins,
					       num_valid_spikes, 
					       mean_direction,
					       mean_vector_length, 
					       rayleigh_p);
	      
	      cout << cells[i] << ' ' 
		   << num_valid_spikes << ' ' << mean_direction << ' ' << mean_vector_length << ' ' << rayleigh_p << ' ' << peak_rate << '\n';
	    }
	  else
	    {// print the histogram
	      for(int x = 0; x < num_bins; x++)
		{
		  cout << cells[i] << ' '
		       << x*degrees_per_bin << ' ' 
		       <<  rate_histo[x] << '\n'; 
		}
	    }
	}
      delete[] whd_adjust;
      delete[] occ_histo;
      delete[] rate_histo;
      delete[] hiRate_network_cp;
    }







  ////////////////////////////////
  /// analysis on time windows ///
  ////////////////////////////////
  if(with_W_opt)
    {
      // find how many time windows there are
      num_windows=0;
      for(int i = 0; i < trial_lines; i++)
	{
	  start_window=start_trial[i];
	  end_window=start_window+window_size_res;
	  while(end_window<=end_trial[i])
	    {
	      num_windows++;
	      end_window=end_window+sliding_res;
	    }
	}
      // allocate memory
      tw = new time_window[num_windows];
      tw_time = new double[num_hiRate_network];
      tw_network = new double[num_hiRate_network];

      // loop for windows
      int wi=0; // window index
      for(int i = 0; i < trial_lines; i++)
	{
	  start_window=start_trial[i];
	  end_window=start_window+window_size_res;
	  while(end_window<=end_trial[i])
	    {
	      tw[wi].num_hiRate=0;
	      tw[wi].trial_no=i+1;
	      tw[wi].mid_time=((start_window-start_trial[i])+(end_window-start_window)/2)/(double)res_sampling_rate;
	      tw[wi].start_time=(start_window-start_trial[i])/(double)res_sampling_rate;
	      tw[wi].end_time=(end_window-start_trial[i])/(double)res_sampling_rate;
	      
	      // calculate the slope and r of network in window
	      for(int j = 0; j < num_hiRate_network;j++) // get the hiRate event within the time window
		{
		  if(hiRate_network[j].trial_no==i+1&&hiRate_network[j].peak_res >= start_window && hiRate_network[j].peak_res < end_window)
		    {
		      tw_time[tw[wi].num_hiRate]=hiRate_network[j].trial_time_sec;
		      tw_network[tw[wi].num_hiRate]=hiRate_network[j].network_world_angle_linear;
		      tw[wi].num_hiRate++;
		    }
		}
	      if(tw[wi].num_hiRate<3)
		{
		  tw[wi].network_r=-1.0;
		  tw[wi].network_slope=-1.0;
		  tw[wi].network_intercept=-1.0;
		}
	      else
		{
		  tw[wi].network_r=correlation(prog_name,tw_time,tw_network, tw[wi].num_hiRate,-1.0);
		  regression_line(prog_name, tw_time, tw_network, tw[wi].num_hiRate, -1.0, tw[wi].network_intercept,tw[wi].network_slope);
		}
	      

	      // get path characteristics
	      start_whd_index=(start_window/res_samples_per_whd_sample)-1;
	      if(start_whd_index<0)
		start_whd_index=0;
	      end_whd_index=(end_window/res_samples_per_whd_sample)-1;
	      if(end_whd_index>=whd_lines)
		{
		  cerr << prog_name << ": end_index>=whd_lines\n";
		  return 1;
		}
	      path_whd_lines=end_whd_index-start_whd_index;
	      // linear
	      double_ptr=linear_speed+start_whd_index; // use a pointer to access the path data
	      tw[wi].mean_linear_velocity=mean(path_whd_lines, double_ptr,-1.0);
	      if(tw[wi].mean_linear_velocity==-1.0)
		{
		  tw[wi].path_distance_cm=-1.0;
		  tw[wi].median_linear_velocity=-1.0;
		}
	      else
		{
		  tw[wi].path_distance_cm=tw[wi].mean_linear_velocity*(window_size_ms/1000);
		  tw[wi].median_linear_velocity=median(path_whd_lines,double_ptr,-1.0);
		}
	      // angular
	      double_ptr=angular_speed+start_whd_index; // use a pointer to access
	      tw[wi].mean_angular_velocity=mean(path_whd_lines,double_ptr,-1.0);
	      if(tw[wi].mean_angular_velocity==-1.0)
		{
		  tw[wi].angular_distance=-1.0;
		  tw[wi].median_angular_velocity=-1.0;
		}
	      else
		{
		  tw[wi].angular_distance=tw[wi].mean_angular_velocity*(window_size_ms/1000);
		  tw[wi].median_angular_velocity=median(path_whd_lines,double_ptr,-1.0);
		}
	      double_ptr=whd+start_whd_index; // use a pointer to access the path data
	      tw[wi].sum_angular_mvt=sum_angular_mvt(prog_name,double_ptr,path_whd_lines,-1.0); 
	      
	      // increase window counter
	      end_window=end_window+sliding_res;
	      start_window=start_window+sliding_res;
	      wi++;
	    }
	}

      // print output
      for(int i = 0; i < num_windows;i++)
	cout << tw[i].trial_no << " " 
	     << tw[i].start_time << " "
	     << tw[i].mid_time << " " 
	     << tw[i].end_time << " "
	     << tw[i].num_hiRate << " " 
	     << tw[i].network_r <<  " " 
	     << tw[i].network_slope << " " 
	     << tw[i].network_intercept << " "
	     << tw[i].path_distance_cm << " "
	     << tw[i].mean_linear_velocity << " "
	     << tw[i].median_linear_velocity << " " 
	     << tw[i].angular_distance << " "
	     << tw[i].mean_angular_velocity << " "
	     << tw[i].median_angular_velocity << " "
	     << tw[i].sum_angular_mvt << "\n";
  

      delete[] tw_time;
      delete[] tw_network;
      delete[] tw;
    }


  // phase of neurons in the network
  if(with_p_opt)
    {
      for(int i = 0; i < cell_lines; i++)
	cout << cells[i] << " " << neuron_phase[i] << '\n';
    }

  // print phase and neighbors in the network
  if(with_n_opt)
    {
      for(int i = 0; i < cell_lines; i++)
	cout << cells[i] << " " << neuron_phase[i] << " " << next_clu_clockwise[i] << " " << next_clu_counterclockwise[i] << '\n';
    }


  // spike-triggered crosscorrelation histogram
  if(with_c_opt)
    {
      for(int i = 0; i < pair_lines; i++)
  	{
  	  target_cell1 = pair1[i];
  	  target_cell2 = pair2[i];
	  one_hd_histo=all_hd_histo+(num_bins_cross*i);
  	  for(int x = 0; x < num_bins_cross; x++)
  	    {
	      cout << target_cell1 << '_' << target_cell2 <<  ' ' 
		   << (x*degrees_per_bin) - 180 << ' ' 
		   << one_hd_histo[x] << '\n'; 
	    }
	}
    }

  // head direction of the animal: trial trial_time_sec hd
  if(with_h_opt)
    {
      // get the within trial time for each whl sample
      int* trial_no_hd = new int[whd_lines];
      double* time_hd = new double[whd_lines];
      int one_res;
      set_array_to_value (trial_no_hd, whd_lines,-1);
      set_array_to_value (time_hd, whd_lines,-1.0);
      // find in which trial is each whl sample
      for(int i = 0; i < whd_lines;i++)
	{
	  one_res=(i*res_samples_per_whd_sample)+res_samples_per_whd_sample;
	  for(int j = 0; j < trial_lines;j++)
	    {
	      if(one_res>=start_trial[j]&&one_res<end_trial[j])
		{
		  trial_no_hd[i]=j+1;
		  time_hd[i]=(one_res-start_trial[j])/(double)res_sampling_rate;
		  j=trial_lines;
		}
	    }
	}
      
      for(int i = 0; i < whd_lines;i++)
	{
	  cout << trial_no_hd[i] << " " << time_hd[i] << " " << whd[i] << '\n';
	}
      delete[] trial_no_hd;
      delete[] time_hd;
    }
  
  // print iRate of all cells with trial and time within trials
  if(with_I_opt)
    {
      int* trial_no = new int[iRate_lines];
      double* time = new double[iRate_lines];

      // for each cell
      for(int k = 0; k < cell_lines; k++) 
	{
	  set_array_to_value (trial_no, iRate_lines,-1);
	  set_array_to_value (time, iRate_lines,-1.0);
	  
	  one_iRate=all_iRate+(iRate_lines*k);
	  one_iRate_time=all_iRate_time+(iRate_lines*k);
	  
	  // get the time and trial of iRate
	  for(int i = 0; i < iRate_lines;i++)
	    {
	      for(int j = 0; j < trial_lines;j++)
		{
		  if(one_iRate_time[i]>=start_trial[j]&&one_iRate_time[i]<end_trial[j])
		    {
		      trial_no[i]=j+1;
		      time[i]=(one_iRate_time[i]-start_trial[j])/(double)res_sampling_rate;
		      j=trial_lines;
		    }
		}
	    }
	  // print the iRate
	  for(int i = 0; i < iRate_lines;i++)
	    {
	      cout << cells[k] << " " << one_iRate[i] << " " << trial_no[i] << " " << time[i] << '\n';
	    }
	}
     
      delete[] trial_no;
      delete[] time;
    }
  
  // high iRate events
  if(with_e_opt)
   {
     for(int i = 0; i < num_hiRate_network;i++)
       {
	 cout  << hiRate_network[i].peak_res << " "
	       << hiRate_network[i].iRate_peak << " "
	       << hiRate_network[i].clu << " "
	       << hiRate_network[i].phase << " "
	       << hiRate_network[i].hd << " "
	       << hiRate_network[i].x << " "
	       << hiRate_network[i].y << " "
	       << hiRate_network[i].network_world_angle << " " 
	       << hiRate_network[i].network_world_angle_linear << " " 
	       << hiRate_network[i].drift << " " 
	       << hiRate_network[i].pre_clu << " "
	       << hiRate_network[i].jump << " "
	       << hiRate_network[i].trial_no << " "
	       << hiRate_network[i].trial_time_sec  << " "
	       << hiRate_network[i].path_duration_ms << " " 
	       << hiRate_network[i].path_distance_cm  << " " 
	       << hiRate_network[i].mean_linear_velocity  << " " 
	       << hiRate_network[i].median_linear_velocity << " " 
	       << hiRate_network[i].angular_distance << " " 
	       << hiRate_network[i].mean_angular_velocity << " " 
	       << hiRate_network[i].median_angular_velocity << " " 
	       << hiRate_network[i].sum_angular_mvt << "\n";
       }
   }
 





  delete[] res;
  delete[] clu;
  delete[] whd;
  delete[] xwhd;
  delete[] ywhd;
  delete[] cells;
  delete[] pair1;
  delete[] pair2;
  delete[] hd_spike;
  delete[] all_occ_histo;  
  delete[] all_hd_histo;
  delete[] num_valid_spikes;
  delete[] neuron_phase;
  delete[] iRate_file_names;
  delete[] all_iRate;
  delete[] all_iRate_time;
  delete[] iRate_threshold;
  delete[] iRate_sorted;
  delete[] hiRate_network;
  delete[] res_hiRate;
  delete[] next_clu_clockwise;
  delete[] next_clu_counterclockwise;
  delete[] angular_speed;
  delete[] linear_speed;
  return 0;
}
