/**************************************************************
Copyright (C) 2014 Kevin Allen
spike_triggered_spatial_crosscorrelation
Purpose: - create the spatial crosscorrelation taking only into account spikes
                 with a maximum inter-spike interval
         - print cross hd maps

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
  bool with_v_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=7;
  int non_opt_arguments; // given by the user
  string pair_file_name; // list of pair
  string interval_file_name; // list of intervals
  int res_sampling_rate=20000; // in Hz
  int res_samples_per_whd_sample=512; // relative to res sampling
  int range= 360;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "c:i:w:s:v")) != -1)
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
	case 'w':
	  {
	    res_samples_per_whd_sample=atoi(optarg);
	    break;
	  }
	case 's':
	  {
	    res_sampling_rate=atoi(optarg);
	    break;
	  }
	case 'v':
	  {
	    with_v_opt=true;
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
      cerr << prog_name<< " resfile clufile whdfile smoothing_factor "
	   << "deg_per_bin min_isi_ms max_isi_ms [-c <file_cell_pair>] [-i <file_interval_list>] [-s<res_sampling_rate>][-w <res_samples_per_whd_samples>]"
	   << "\n \n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu jc24-1404-0405.whd 1 10 2000 4000" << '\n';
      cerr << '\n';
      cerr <<"option -c, then give the name of a file with list of cell pairs\n";
      cerr <<"option -i, then give the name of a file with a list of intervals\n";
      cerr <<"option -s, give the sampling rate\n";
      cerr <<"option -w, give the number of res values per whd value\n";
      cerr <<"option -v, will output clu num_spikes mean_direction mean_vector_length rayleigh_p peak_rate\n";
      cerr <<"file_pair_list is a list of two clu ids per line\n";
      cerr <<"file_interval_list is a list of intervals, two intergers per line with a blank space in between\n";
      cerr << "you gave: "  << non_opt_arguments << " non opt arguments\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  // variables for file names
  string res_file_name;
  string clu_file_name;
  string whd_file_name;
  double smoothing_factor;
  int degrees_per_bin;
  double min_isi_ms;
  double max_isi_ms;
  res_file_name = argv[optind];
  clu_file_name = argv[optind+1];
  whd_file_name = argv[optind+2];
  sscanf(argv[optind+3], "%lf", &smoothing_factor);
  sscanf(argv[optind+4], "%d", &degrees_per_bin);
  sscanf(argv[optind+5], "%lf", &min_isi_ms);
  sscanf(argv[optind+6], "%lf", &max_isi_ms);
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
  if (degrees_per_bin < 1)
    { 
      cerr <<prog_name <<": degrees_per_bin should be an integer larger than 1\n";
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


    
  // pointers to array for the data of the files
  int* res;
  int* clu;
  int* pair1; // cell list
  int* pair2;
  double* x_whd;
  double* y_whd;
  double* hd_whd;
  double* hd_spike; // hd of spikes
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int num_cells; // from the clu file
  // to know how many lines there are in each file
  int res_lines = 0;
  int clu_lines = 0;
  int whd_lines = 0;
  int pair_lines = 0;
  int interval_lines = 0;
  
  // pointers to arrays to store the different maps
  double* all_occ_histo;
  double* one_hd_histo;
  double* all_hd_histo;
  int* num_valid_spikes;
  int target_cell1; // clu no
  int target_cell2;
  
  ///////// variables that set the size of the maps ///////////////
  int num_bins; // number of bins in x dimension in each histograms

  double ms_per_sample = (double)res_samples_per_whd_sample/((double)res_sampling_rate/1000); 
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
  /////////////// read the whd file /////////////
  ////////////////////////////////////////////////
  if(! file_length(prog_name,whd_file_name, whd_lines))
    {
      delete[] res;
      delete[] clu;
      return 1;
    }
  x_whd = new double[whd_lines];
  y_whd = new double[whd_lines];
  hd_whd = new double[whd_lines];
  if(! read_three_columns_file(prog_name, whd_file_name, x_whd, y_whd, hd_whd,whd_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] x_whd;
      delete[] y_whd;
      delete[] hd_whd;
      return 1;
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
	 delete[] x_whd;
	 delete[] y_whd;
	 delete[] hd_whd;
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
	 delete[] x_whd;
	 delete[] y_whd;
	 delete[] hd_whd;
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
	  delete[] x_whd;
	  delete[] y_whd;
	  return 1;
	}
      // get the data in the array res_data
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] x_whd;
	  delete[] y_whd;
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
      delete[] x_whd;
      delete[] y_whd;
      delete[] start_interval;
      delete[] end_interval;
      return 1;
    }
  
  
  /////////////////////////////////////////////////////////////////////////
  ///////// set the size of the histograms ///////////////
  /////////////////////////////////////////////////////////////////////////
  if (range%degrees_per_bin!=0)
    {
      cerr << prog_name << ": "<< range << "/" << degrees_per_bin << " is not an integer\n";
      while(range%degrees_per_bin!=0)
	{degrees_per_bin++;}
      cerr << "deg_per_bin adjusted to "<< degrees_per_bin << '\n'; 
    }
  num_bins=range/degrees_per_bin;

  all_occ_histo = new double[num_bins*pair_lines];
  all_hd_histo = new double[num_bins*pair_lines];
  hd_spike = new double[res_lines];
  num_valid_spikes = new int[pair_lines];
  

  create_hd_cross_firing_histo_spike_triggered(prog_name,num_bins, degrees_per_bin,
					       pair1,pair2,pair_lines,
					       hd_whd, whd_lines,
					       res, clu, res_lines, 
					       hd_spike, 
					       num_valid_spikes,
					       start_interval, end_interval, interval_lines, 
					       all_occ_histo, all_hd_histo, 
					       ms_per_sample, res_samples_per_whd_sample, smoothing_factor,
					       min_isi_ms, max_isi_ms, res_sampling_rate);
  
  if(with_v_opt==false)
    {
      for(int i = 0; i < pair_lines; i++)
  	{
  	  target_cell1 = pair1[i];
  	  target_cell2 = pair2[i];
	  one_hd_histo=all_hd_histo+(num_bins*i);
  	  for(int x = 0; x < num_bins; x++)
  	    {
	      cout << target_cell1 << '_' << target_cell2 <<  ' ' 
		   << (x*degrees_per_bin) - 180 << ' ' 
		   << one_hd_histo[x] << '\n'; 
  		}
  	    }
  	}
  if (with_v_opt)
     {
       double peak_rate,mean_direction,mean_vector_length,rayleigh_p;
       
       for (int i = 0; i < pair_lines; i++)
	 {
	   target_cell1 = pair1[i];
	   target_cell2 = pair2[i];
	   one_hd_histo = all_hd_histo+(num_bins*i);
	   
	  // get the maximum firing rate in the histogram, add this also to shuffled data
	   peak_rate=find_max(num_bins,one_hd_histo);
	   
	   circ_stats_firing_rate_histogram(prog_name,
					    one_hd_histo,
					    num_bins,
					    num_valid_spikes[i], 
					    mean_direction,
					    mean_vector_length, rayleigh_p);
	  
	   cout << target_cell1 << '_' << target_cell2 << ' ' 
		<< num_valid_spikes[i] << ' ' << mean_direction << ' ' << mean_vector_length << ' ' << rayleigh_p << ' ' << peak_rate << '\n';
	 }




     }

    
  delete[] res;
  delete[] clu;
  delete[] x_whd;
  delete[] y_whd;
  delete[] pair1;
  delete[] pair2;
  delete[] hd_spike;
  delete[] all_occ_histo;  
  delete[] all_hd_histo;
  delete[] start_interval;
  delete[] end_interval;
  delete[] num_valid_spikes;
  return 0;

}
