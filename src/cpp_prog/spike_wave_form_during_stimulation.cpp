/**************************************************************
Copyright (C) 2012 Kevin Allen
Source file: spike_wave_form_during_stimulation.cpp
Purpose: Assess the possible difference in spike wave form outside and inside intervals (possibly laser stimulation intervals).
               -> print the mean wave form inside or outside the intervals
               -> print the probability that the spikes inside the intervals are from the same population as those within

Steps: 1) Get the mean spike wave form outside the intervals.
           2) Calculate how many spikes there are inside intervals.
           3) Get the mean spike wave form inside the intervals.
           4) Calculate the difference between mean wave form inside and outside intervals
           5.1) Do shuffling: select random sample of spikes from outside the intervals, 
           5.2) Get the mean wave, then get the mean difference with the population mean
           5.3) Compare the distribution of mean difference during shuffling with that observed between population mean and mean within intervals 

To speed up things, the program will read the entire recording on the list of channel given and store that in memory
That could potentially be very large, but then one can just use a list of pointer to the spikes and no need to copy the spikes for
calculation.
           
Author:Kevin Allen
Date:30.05.2012
***************************************************************/
#include <stdlib.h>
#include <string>
#include <iostream>
#include <fstream>
#include <math.h>
#include <unistd.h> // gnu c library
#include <cmath>
#include <assert.h>
#include "libelectro.h"
#include "../../config.h"
using namespace std;

int sort_spikes_within_without(int* res, int* clu, int res_lines, int* res_in_per_clu, int& num_res_in_per_clu, int* res_out_per_clu, int& num_res_out_per_clu, int clu_id, bool* spike_is_inside);
int get_mean_spike_wave_form(int* res,int num_res,int wire,short* data,long num_data,double* mean_wave_form,int window_size);
double difference_root_mean_square(double** d1, double** d2,int size,int num_wires);
int random_selection_list(int* list,int list_size, int* selection, int selection_size);
/////////////////////////main function ///////////////////////
int main(int argc, char *argv[])
{
  // parce the arguments from the command line
  int num_arg_needed=9; // required
  int non_opt_arguments; // given by the user
  char *prog_name=argv[0];
  double low_band_pass=0;
  double high_band_pass=0;
  double divider_mv=1; // to divide the data points to get mv instead of arbitrary scale
  int num_shufflings=500; // to get the probability
  string interval_file_name;
  bool with_w_opt=false; // print spike wave form
  bool with_n_opt=false; // flag to normalized the mean to 0
  bool with_i_opt=false; // to normalized from 0 to 1
  bool with_l_opt=false; // lower limit of band pass filtering
  bool with_h_opt=false; // higher limit of band pass filtering
  bool with_f_opt=false; // use many files instead of one
  bool with_d_opt=false; // divide the ouput by a number to get mv scale
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "wnml:h:fi:d:s:")) != -1)
    {
      switch (opt)
	{
	case 'w': // print spike wave form
	  {
	    with_w_opt=true;
	    break;
	  }
	case 'n': // normalized histo mean = 0
	  {
	    with_n_opt=true;
	    break;
	  }
	case 'l': // to do filtering
	  {
	    with_l_opt=true;
	    low_band_pass=atof(optarg);
	    break;
	  }
	case 'h': // to do filtering
	  {
	    with_h_opt=true;
	    high_band_pass=atof(optarg);
	    break;
	  }
	case 'i': // for the interval file
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
	  }
	case 'f': // work with many data file
	  {
	    with_f_opt=true;
	    break;
	  }
	case 'd': // divide to micro volt
	  {
	    with_d_opt=true;
	    divider_mv=atof(optarg);
	    break;
	  }
	case 's': // number of shuffling
	  {
	    num_shufflings=atoi(optarg);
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
      cerr << "assess differences in spike wave form between spikes inside and outside intervals for a list of cells\n";
      cerr << "Usage for " << prog_name << " is \n";
      cerr << prog_name    // wnml:h:fi:td:c:
	   << " file.res file.clu file.dat file.intervals file.channel.list num_channels file.cells win_size_in_ms sampling_rate [-w][-n][-m][-f][-i interval_file][-l lowfreq] [-h highfreq][-t][-d][-s]\n";
      cerr <<"Here is an example: "<< prog_name << " ka000.res.1 ka000.clu.1 fka000_01.dat laser.interval.file tetrode.channel.list 33 cell_list 200 20000" << '\n';
      cerr << '\n' << "note that this program work one tetrode at a time using the clu and res files relative to each tetrode\n";
      cerr <<"file.intervals are the intervals for which the spikes are compare to other spikes\n"
	   <<"channel.list is a list of channels representing a tetrode\n\n";
      cerr <<"Option -w, will output the mean wave form within and outside intervals\n";
      cerr <<"Option -i, then give the name of a file containing intervals, analysis will be limited to these intervals\n";
      cerr <<"Option -l -h, give the low and high limit of band pass filtering if needed\n";
      cerr <<"Option -f, change the first argument from the name of a dat file to the name of a file containing a list of dat files.\n" ;
      cerr <<"Option -s, set the number of shufflings performed\n";
      cerr <<"Option -d, give a number by which to divide the output to optain the wanted scale (e.g. mV)\n";
      cerr << "Output with -w: cell wire time mean_wave_within mean_wave_without\n";
      cerr << "Output without -w: cell difference_within_and_without_rms mean_difference_shuffle sd_shuffle difference_probability num_spikes_in num_spikes_out num_wires\n";
      cerr << "you gave " << non_opt_arguments << " arg and it needs " << num_arg_needed << "\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }

  // get the required, non-option arguments
  string res_file_name = argv[optind];
  string clu_file_name= argv[optind+1];
  string dat_file_name= argv[optind+2];
  string laser_interval_file_name=argv[optind+3];
  string wire_file_name= argv[optind+4];
  int num_channels;
  sscanf(argv[optind+5], "%d", &num_channels);
  string cells_file_name=argv[optind+6];
  double window_size_ms; // in ms
  sscanf(argv[optind+7], "%lf", &window_size_ms);  
  int sampling_rate;
  sscanf(argv[optind+8], "%d", &sampling_rate);
  
  int *res;
  int *clu;
  string* dat_file_names;
  int *start_laser_interval;
  int *end_laser_interval;
  int *start_laser_interval_index;
  int *end_laser_interval_index;
  int *wire;
  int *cells;
  int res_lines=0;
  int clu_lines=0;
  int dat_file_lines=0;
  int laser_interval_lines=0;
  int wire_lines=0;
  int cells_lines=0;
  int num_cells=0;
  
  bool* spike_is_inside;
  struct group_data_file_si gdf; // represent a group of data file
  short int** data; // 2d array for the raw data

  int window_size; // in res
  window_size=window_size_ms*sampling_rate/1000;
 
  int m=32768; // for fft
  int* start_interval; // for the -i option
  int* end_interval;
  int* start_interval_index;
  int* end_interval_index;
  int interval_lines;
  
  int* res_in_per_clu;
  int* res_out_per_clu;
  int num_res_in_per_clu;
  int num_res_out_per_clu;

  int min_num_res_in_per_clu=25; // should be enough to get a good estimate of wave form 
  int min_num_res_out_per_clu=150; // should be large enough that we can samples different spikes from it 

  double** mean_wave_form_without;
  double** mean_wave_form_within;
  double difference_within_and_without_rms;
  double difference_probability;
  double* shuffled_differences;
  double mean_difference_shuffle;
  double sd_shuffle;
  srand((unsigned)time(0));
  

  // check for the validity of the arguments given

  if (sampling_rate<=0)
    {
      cerr << prog_name << ": sampling_rate should be larger than 0 but is " << sampling_rate << "\n";
      return(1);
    }
  if ( 0 != window_size % 2)
    {
      cerr << prog_name << ", window_size_ms*sampling_rate/1000 is not an even number:" << window_size << '\n';
      window_size=window_size+1;
      cerr << "adjusted to higher even value: " << window_size << '\n';
    }
  if (num_channels < 1)
    {
      cerr << prog_name << ", num_channels is < 1: " << num_channels << '\n';
      return(1);
    }
  if (window_size<2) 
    {
      cerr << prog_name << ", window_size_ms is < 2: " << window_size_ms << '\n';
      return(1);
    }
  if (with_h_opt!=with_l_opt)
    {
      cerr << prog_name << ": If you use the option l, you must also use the option h\n";
      return(1);
    }

  if (with_h_opt)
    {
      if (low_band_pass < 0 || low_band_pass > sampling_rate/2)
  	{
	  cerr << "low_band_pass should be larger or equal to 0 and not larger than  " << sampling_rate/2 << "\n";
	  cerr << "you gave low " << low_band_pass << " and high " << high_band_pass << '\n';
	  cerr <<  "in print_filter_channel\n" ;
	  return 1;
  	}
      
      if (high_band_pass < low_band_pass || high_band_pass > sampling_rate/2)
  	{
	  cerr << "high_band_pass should be between " << low_band_pass << " and " << sampling_rate/2 << "\n";
	  cerr <<  "in print_filter_channel\n" ;
	  return 1;
  	}
    }
  /////////////////////////////////////////////////
  /// prepare the dat files        ////
  /////////////////////////////////////////////////
  if (with_f_opt==true) // argv 1 is a file with a list of file name in it
    {
      // read the file and get the data file names
      if(! file_length(prog_name,dat_file_name,dat_file_lines))
  	{
  	  return 1;
  	}
      dat_file_names = new string [dat_file_lines];
      if(! read_one_column_file(prog_name, dat_file_name,dat_file_names,dat_file_lines))
  	{
  	  delete[] dat_file_names;
  	  return 1;
  	}
    }
  else // argv 1 is the data file
    {
      dat_file_lines=1;
      dat_file_names = new string [dat_file_lines];
      dat_file_names[0]=dat_file_name;
    }

  // initialize the group of files to get the raw data from
  if(init_group_data_file_si(&gdf,dat_file_names,dat_file_lines,num_channels)!=0)
    {
      delete[] dat_file_names;
      return 1;
    }

  /////////////////////////////////////////////
 //////////////// read the res file//////////
 /////////////////////////////////////////////
  if(! file_length(prog_name,res_file_name, res_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      return 1;
    }
  res = new int [res_lines];
  if(! read_one_column_file(prog_name, res_file_name, res, res_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      return 1;
    }
  ////////////////////////////////////////////
  //////////////// read the clu file//////////
  ////////////////////////////////////////////
  if(! file_length(prog_name, clu_file_name, clu_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      return 1;
    }
  clu = new int[clu_lines-1];
  if(! read_clu_file(prog_name, clu_file_name, clu, clu_lines, num_cells))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      return 1;
    }
  ////////////////  check for length of clu and res files ///////////////
  if (res_lines != clu_lines -1)
    {
      cerr <<prog_name <<": problem with the length of " 
	   << res_file_name << " and " << clu_file_name <<'\n';
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      return 1;
    }

  
  /////////////////////////////////////////////////
  //////////////// read the interval file//////////
  /////////////////////////////////////////////////
  if(with_i_opt==true)
    {
      if(! file_length(prog_name,interval_file_name, interval_lines))
  	{
	  clean_group_data_file_si(&gdf);
	  delete[] dat_file_names;
	  delete[] res;
	  delete[] clu;
	  return 1;
  	}
      // get the data in the array res_data
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
  	{
	  clean_group_data_file_si(&gdf);
	  delete[] dat_file_names;
	  delete[] res;
	  delete[] clu;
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
      end_interval[0] =gdf.num_samples_all_files; // get the largest res value and add 1 to analys all spikes
    }
  
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,interval_lines,start_interval,end_interval))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      return 1;
    }
  
  // get the res index for each interval
  start_interval_index = new int [interval_lines];
  end_interval_index = new int [interval_lines];
  if(! res_index_for_intervals(prog_name, interval_lines,start_interval, end_interval, res_lines, res, start_interval_index, end_interval_index))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      return 1;
    }
  
  // set the values in the clu file that are outside intervals to -1, so will not be considered
  // this way, no need to care about the -i option intervals below
  set_res_outside_interval_to_minus_one(interval_lines,
					start_interval_index,
					end_interval_index,
					res_lines,
					clu);
    
  
  ///////////////////////////////////////////////////////////
  // read the stimulation intervals file ///
  ///////////////////////////////////////////////////////////
  if(! file_length(prog_name,laser_interval_file_name, laser_interval_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      return 1;
    }
  // get the data in the array res_data
  start_laser_interval = new  int[laser_interval_lines];
  end_laser_interval = new int [laser_interval_lines];
  if(! read_two_columns_file(prog_name, laser_interval_file_name, start_laser_interval, end_laser_interval, laser_interval_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      return 1;
    }
  
   
  // make sure the intervals are sorted chronologically
  if(! check_interval_chronology(prog_name,laser_interval_lines,start_laser_interval,end_laser_interval))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      return 1;
    }

  start_laser_interval_index = new int[laser_interval_lines];
  end_laser_interval_index= new int[laser_interval_lines];
  if(! res_index_for_intervals(prog_name, laser_interval_lines,start_laser_interval, end_laser_interval, res_lines, res, start_laser_interval_index, end_laser_interval_index))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_laser_interval_index;
      delete[] end_laser_interval_index;
      return 1;
    }


  ///////////////////////////////////
  // read the wire list  //
  ///////////////////////////////////
  if(! file_length(prog_name,wire_file_name, wire_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      delete[] start_laser_interval_index;
      delete[] end_laser_interval_index;
      return 1;
    }
  wire = new int [wire_lines];
  if(! read_one_column_file(prog_name, wire_file_name, wire, wire_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      delete[] start_laser_interval_index;
      delete[] end_laser_interval_index;
      delete[] wire;
      return 1;
    }
  ///////////////////////////////////
  // read the cells list  //
  ///////////////////////////////////
  if(! file_length(prog_name,cells_file_name, cells_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      delete[] start_laser_interval_index;
      delete[] end_laser_interval_index;
      delete[] wire;
      return 1;
    }
  cells = new int [cells_lines];
  if(! read_one_column_file(prog_name, cells_file_name, cells, cells_lines))
    {
      clean_group_data_file_si(&gdf);
      delete[] dat_file_names;
      delete[] res;
      delete[] clu;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_laser_interval;
      delete[] end_laser_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      delete[] start_laser_interval_index;
      delete[] end_laser_interval_index;
      delete[] wire;
      delete[] cells;
      return 1;
    }
    
 

  // set the spikes as within or outside the laser intervals
  spike_is_inside=new bool [res_lines];
  are_spikes_within_intervals(res,res_lines,start_laser_interval_index, end_laser_interval_index,laser_interval_lines,spike_is_inside);

  
  // get the data from each wire in memory
  data = new short* [wire_lines];
  for (int i = 0; i < wire_lines; i++)
    {
      data[i] = new short [gdf.num_samples_all_files];
    }
 
  for (int i = 0; i < wire_lines; i++)
    {
      if ((group_data_file_si_get_data_one_channel(&gdf,wire[i],data[i],0,gdf.num_samples_all_files))!=0)
	{
	  clean_group_data_file_si(&gdf);
	  delete[] dat_file_names;
	  delete[] res;
	  delete[] clu;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] start_laser_interval;
	  delete[] end_laser_interval;
	  delete[] start_interval_index;
	  delete[] end_interval_index;
	  delete[] start_laser_interval_index;
	  delete[] end_laser_interval_index;
	  delete[] wire;
	  delete[] cells;
	  for (int j = 0; j < wire_lines;j++)
	    {
	      delete[] data[j];
	    }
	  delete[] data;
	  return 1;
	}
      if(with_d_opt==true)
	{
	  for(int j =0; j < gdf.num_samples_all_files;j++)
	    {data[i][j]=data[i][j]/divider_mv;}
	}
    }
  // do the filtering
  if (with_l_opt)
    {
      for (int i = 0; i < wire_lines; i++)
	{
	  band_pass_filter_one_channel_fftw(prog_name,data[i],gdf.num_samples_all_files, m,sampling_rate,low_band_pass,high_band_pass);
	}
    }

  // allocate memory for mean wave form
  mean_wave_form_without = new double*[wire_lines]; 
  for (int i = 0; i < wire_lines; i++)
    {
      mean_wave_form_without[i] = new double [window_size];
    }
  mean_wave_form_within = new double*[wire_lines]; 
  for (int i = 0; i < wire_lines; i++)
    {
      mean_wave_form_within[i] = new double [window_size];
    }
  
  
  // allocate memory for the spikes of each cell
  res_in_per_clu = new int[res_lines]; //max size possible
  res_out_per_clu = new int[res_lines];
  shuffled_differences = new double [num_shufflings];

  for(int i = 0 ; i < cells_lines; i++)
    {
      sort_spikes_within_without(res, clu, res_lines, res_in_per_clu, num_res_in_per_clu, res_out_per_clu,num_res_out_per_clu,cells[i], spike_is_inside);
      // check if that cells has enough spikes to do that analysis
      //      cerr << num_res_in_per_clu << " " << min_num_res_in_per_clu << " " << num_res_out_per_clu << " " << min_num_res_out_per_clu << '\n';
      if(num_res_in_per_clu>min_num_res_in_per_clu&&num_res_out_per_clu>min_num_res_out_per_clu)
  	{
  	  for (int j = 0; j < wire_lines;j++)
  	    {
  	      get_mean_spike_wave_form(res_in_per_clu,num_res_in_per_clu,wire[j],data[j],gdf.num_samples_all_files,mean_wave_form_within[j],window_size);
	    }
  	  for (int j = 0; j < wire_lines;j++)
  	    {
  	      get_mean_spike_wave_form(res_out_per_clu,num_res_out_per_clu,wire[j],data[j],gdf.num_samples_all_files,mean_wave_form_without[j],window_size);
  	    }

	  if (with_w_opt==true) // print wave form
	    {
	      for(int j = 0; j < wire_lines; j++) 
		{
		  for(int k = 0; k < window_size; k++)
		    {
		      cout << cells[i] << " " <<   j << " " << k*window_size_ms/window_size << " " << mean_wave_form_within[j][k] << " " << mean_wave_form_without[j][k] << '\n';
		    }
		}
	    }
	  if (with_w_opt==false)
	    {
	      difference_within_and_without_rms=difference_root_mean_square(mean_wave_form_within, mean_wave_form_without,window_size,wire_lines);
	      for (int j = 0; j < num_shufflings; j++)
		{
		  // get random spikes from res_out_per_clu and put them in res_in_per_clu
		  random_selection_list(res_out_per_clu, num_res_out_per_clu, res_in_per_clu, num_res_in_per_clu);
		  // calculate the mean wave form of that pseudo res_in_per_clu
		  for (int k = 0; k < wire_lines;k++)
		    {
		      get_mean_spike_wave_form(res_in_per_clu,num_res_in_per_clu,wire[k],data[k],gdf.num_samples_all_files,mean_wave_form_within[k],window_size);
		    }
		  // calculate the rms with the pseudo res_res_out_per_clu mean wave from
		  shuffled_differences[j]=difference_root_mean_square(mean_wave_form_within, mean_wave_form_without,window_size,wire_lines);
		  //	  cout << "shuf " << j << " " << shuffled_differences[j] << '\n';
		}
	      //get the probability of the observed difference using shuffling distribution
	      difference_probability=probability_of_being_equal_or_larger(shuffled_differences,
									  num_shufflings,
									  difference_within_and_without_rms);

	      mean_difference_shuffle=mean(num_shufflings, shuffled_differences);
	      sd_shuffle=standard_deviation(num_shufflings,shuffled_differences);
	      
	      cout << cells[i] <<  " " 
		   << difference_within_and_without_rms << " " 
		   << mean_difference_shuffle << " " 
		   << sd_shuffle << " " 
		   << difference_probability << " " 
		   << num_res_in_per_clu << " " 
		   << num_res_out_per_clu << " " 
		   << wire_lines << '\n';
	    }
	}
    }
  
  // ////////////////// free memory /////////////////////////////
  clean_group_data_file_si(&gdf);
  delete[] dat_file_names;
  delete[] res;
  delete[] clu;
  delete[] start_interval;
  delete[] end_interval;
  delete[] start_laser_interval;
  delete[] end_laser_interval;
  delete[] start_interval_index;
  delete[] end_interval_index;
  delete[] wire;
  delete[] cells;
  delete[] spike_is_inside;
  for (int i = 0; i < wire_lines;i++)
    {
      delete[] data[i];
      delete[] mean_wave_form_without[i];
      delete[] mean_wave_form_within[i];
    }
  delete[] data;
  delete[] mean_wave_form_without;
  delete[] mean_wave_form_within;
  delete[] res_in_per_clu;
  delete[] res_out_per_clu;
  delete[] shuffled_differences;
  return 0;
}

int sort_spikes_within_without(int* res, int* clu, int res_lines, int* res_in_per_clu, int& num_res_in_per_clu, int* res_out_per_clu, int& num_res_out_per_clu, int clu_id, bool* spike_is_inside)
{
  // assumes that res_in_per_clu and res_out_per_clu arrays have a size of res_lines
  num_res_in_per_clu=0;
  num_res_out_per_clu=0;
  int num_spikes_per_clu=0;
  for (int i = 0; i < res_lines;i++)
    {
      if(clu[i]==clu_id)
	{
	  num_spikes_per_clu++;
	  if(spike_is_inside[i]==true)
	    {
	      res_in_per_clu[num_res_in_per_clu]=res[i];
	      num_res_in_per_clu++;
	    }
	  else
	    {
	      res_out_per_clu[num_res_out_per_clu]=res[i];
	      num_res_out_per_clu++;
	    }
	}
    }
  return 0;
}

int get_mean_spike_wave_form(int* res,int num_res,int wire,short* data,long num_data,double* mean_wave_form,int window_size)
{
  if(num_res<1)
    {
      cout << "get_mean_spike_wave_form: num_res is " << num_res << " but should be larger than 0\n";
      return 1;
    }
 if(num_data<1)
    {
      cout << "get_mean_spike_wave_form: num_data is " << num_data << " but should be larger than 0\n";
      return 1;
    }
 if(window_size<1)
   {
      cout << "get_mean_spike_wave_form: window_size is " << window_size << " but should be larger than 0\n";
      return 1;
    }
 int half=window_size/2;
 short* pt;
 for (int i = 0; i < window_size; i++)
   {
     mean_wave_form[i]=0;
   }
 for (int i = 0; i < num_res; i++)
   {
     // if we have all the spike in the data
     if(res[i]-half>=0&&res[i]+half<num_data)
       {
	 pt=data+res[i]-half;
	 for (int j = 0; j < window_size; j++)
	   {
	     mean_wave_form[j]+=pt[j]/(double)num_res;
	   }	  
       }
   }
 return 0;
}
double difference_root_mean_square(double** d1, double** d2,int size,int num_wires)
{
  // get the rms of the difference between d1 and d2 for the four channels together
  double rms =0;
  for (int i = 0; i < num_wires;i++)
    {
      for (int j = 0; j < size; j++)
	{
	  rms+=((d1[i][j]-d2[i][j])*(d1[i][j]-d2[i][j]))/(size*num_wires);
	}
    }
  return sqrt(rms);
}
int random_selection_list(int* list,int list_size, int* selection, int selection_size)
{
  // select randomly data in list and put them in vector selection.
  int index;
 
  for (int i = 0; i < selection_size; i++)
    {
      index=rand()%list_size;
      assert(index<list_size&&index>=0);
      selection[i]=list[index];
    }
  return 0;
}
