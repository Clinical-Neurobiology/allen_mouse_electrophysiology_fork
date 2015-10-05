/**************************************************************
Copyright (C) 2014 Kevin Allen
spike_triggered_hd_histogram
Purpose: - create the hd histo using reference spikes and time windown around ref spikes
         - print hd maps (from -180 to 180 deg)

Author:Kevin Allen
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
  bool with_o_opt=false;
  bool with_h_opt=false;
  bool with_r_opt=false;
  string prog_name=argv[0];
  int num_arg_needed=7;
  int non_opt_arguments; // given by the user
  string cell_file_name; // list of pair
  string interval_file_name; // list of intervals
  string reference_file_name; // 
  int res_sampling_rate=20000; // in Hz
  int res_samples_per_whd_sample=512; // relative to res sampling
  int range= 360;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "oc:i:w:s:vh:r")) != -1)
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
	case 'h':
	  {
	    with_h_opt=true;
	    reference_file_name=optarg;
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
	case 'o':
	  {
	    with_o_opt=true;
	    break;
	  }
	case 'r':
	  {
	    with_r_opt=true;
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
	   << "deg_per_bin min_isi max_isi [-c <file_cell_list>] [-i <file_interval_list>] [-s<res_sampling_rate>][-w <res_samples_per_whd_samples>]"
	   << "\n \n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu jc24-1404-0405.whd 1 10 1000 2000" << '\n';
      cerr << '\n';
      cerr <<"option -c, then give the name of a file with list of cells\n";
      cerr <<"option -i, then give the name of a file with a list of intervals\n";
      cerr <<"option -s, give the sampling rate\n";
      cerr <<"option -w, give the number of res values per whd value\n";
      cerr <<"option -v, will output clu num_spikes mean_direction mean_vector_length rayleigh_p peak_rate\n";
      cerr <<"option -o, will output occupancy maps\n";
      cerr <<"option -h, use a different file to give the reference events\n";
      cerr <<"option -r, change min_isi to a negative number\n";
      cerr <<"file_cell_list is a list of one clu id per line\n";
      cerr <<"file_interval_list is a list of intervals, two intergers per line with a blank space in between\n";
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

  if(with_r_opt)
    min_isi_ms=0-min_isi_ms;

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
  int* cells; // cell list
  double* x_whd;
  double* y_whd;
  double* hd_whd;
  double* hd_spike; // hd of spikes
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int num_cells; // from the clu file
  int* clur=NULL;
  int* resr=NULL;

  // to know how many lines there are in each file
  int res_lines = 0;
  int clu_lines = 0;
  int whd_lines = 0;
  int cell_lines = 0;
  int interval_lines = 0;
  int reference_lines=0;

  
  // pointers to arrays to store the different maps
  double* all_occ_histo;
  double* one_hd_histo;
  double* all_hd_histo;
  int* num_valid_spikes;
  int target_cell; // clu no

  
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
  ////// read the cell list file if needed/////
  ////////////////////////////////////////////////////////////
  if (with_c_opt==true)
    {
     if(! file_length(prog_name,cell_file_name, cell_lines))
       {
	 delete[] res;
	 delete[] clu;
	 delete[] x_whd;
	 delete[] y_whd;
	 delete[] hd_whd;
	 return 1;
       }
     cells = new int [cell_lines];
     
     if(! read_one_column_file(prog_name, 
			       cell_file_name, 
			       cells,
			       cell_lines))
       {
	 delete[] res;
	 delete[] clu;
	 delete[] x_whd;
	 delete[] y_whd;
	 delete[] hd_whd;
	 delete[] cells;
	 return 1;
       }
   }
 else // process all possible cells
   {
     cell_lines=num_cells;
     cells = new int [cell_lines];
     for(int i = 0; i < num_cells; i++)
       {
	 cells[i]=i+1;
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
      delete[] x_whd;
      delete[] y_whd;
      delete[] start_interval;
      delete[] end_interval;
      return 1;
    }
  

  // read a file with reference events in it (clu restime)
  if(with_h_opt) 
    {
      
      if(! file_length(prog_name,reference_file_name, reference_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] x_whd;
	  delete[] y_whd;
	  delete[] start_interval;
	  delete[] end_interval;
	  return 1;
	}
      // get the data in the array res_data
      clur = new  int[reference_lines];
      resr = new int [reference_lines];
      if(! read_two_columns_file(prog_name, reference_file_name, clur, resr, reference_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] x_whd;
	  delete[] y_whd;
	  delete[] cells;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] clur;
	  delete[] resr;
	  return 1;
	}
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

  all_occ_histo = new double[num_bins*cell_lines];
  all_hd_histo = new double[num_bins*cell_lines];
  hd_spike = new double[res_lines];
  num_valid_spikes = new int[cell_lines];
  

  if(with_h_opt==false)
    {
      if(min_isi_ms<0)
	{
	  cerr << prog_name << ": min_isi_ms smaller than 0 not yet implemented\n";
	  return -1;
	}
      create_hd_firing_histo_spike_triggered(prog_name,num_bins, degrees_per_bin,
					     cells,cell_lines,
					     hd_whd, whd_lines,
					     res, clu, res_lines, 
					     hd_spike, 
					     num_valid_spikes,
					     start_interval, end_interval, interval_lines, 
					     all_occ_histo, all_hd_histo, 
					     ms_per_sample, res_samples_per_whd_sample, 
					     smoothing_factor, min_isi_ms, max_isi_ms, res_sampling_rate);
    }

  if(with_h_opt==true)
    {
      create_hd_firing_histo_reference_triggered(prog_name,num_bins, degrees_per_bin,
						 cells,cell_lines,
						 hd_whd, whd_lines,
						 resr, clur, reference_lines,
						 res, clu, res_lines, 
						 hd_spike, 
						 num_valid_spikes,
						 start_interval, end_interval, interval_lines, 
						 all_occ_histo, all_hd_histo, 
						 ms_per_sample, res_samples_per_whd_sample, 
						 smoothing_factor, min_isi_ms, max_isi_ms, res_sampling_rate);

      delete[] clur;
      delete[] resr;
    }





  if(with_v_opt==false&&with_o_opt==false)
    {
      for(int i = 0; i < cell_lines; i++)
  	{
  	  target_cell=cells[i];
  	  one_hd_histo=all_hd_histo+(num_bins*i);
  	  for(int x = 0; x < num_bins; x++)
  	    {
  	      cout << target_cell << ' ' 
  		   << (x*degrees_per_bin) - 180 << ' ' 
  		   << one_hd_histo[x] << '\n'; 
	    }
	}
    }

  if(with_o_opt)
    {
      for(int i = 0; i < cell_lines; i++)
  	{
  	  target_cell=cells[i];
  	  one_hd_histo=all_occ_histo+(num_bins*i);
  	  for(int x = 0; x < num_bins; x++)
  	    {
  	      cout << target_cell << ' ' 
  		   << (x*degrees_per_bin) - 180 << ' ' 
  		   << one_hd_histo[x] << '\n'; 
	    }
	}
    }
  
  if (with_v_opt)
     {
       double peak_rate,mean_direction,mean_vector_length,rayleigh_p;
       for (int i = 0; i < cell_lines; i++)
  	 {
  	   target_cell = cells[i];
  	   one_hd_histo = all_hd_histo+(num_bins*i);
	   
  	  // get the maximum firing rate in the histogram, add this also to shuffled data
  	   peak_rate=find_max(num_bins,one_hd_histo);
	   circ_stats_firing_rate_histogram(prog_name,
  					    one_hd_histo,
  					    num_bins,
  					    num_valid_spikes[i], 
  					    mean_direction,
  					    mean_vector_length, rayleigh_p);
	  
  	   cout << target_cell << ' ' 
  		<< num_valid_spikes[i] << ' ' << mean_direction << ' ' << mean_vector_length << ' ' << rayleigh_p << ' ' << peak_rate << '\n';
  	 }
     }
   
  delete[] res;
  delete[] clu;
  delete[] x_whd;
  delete[] y_whd;
  delete[] cells;
  delete[] hd_spike;
  delete[] all_occ_histo;  
  delete[] all_hd_histo;
  delete[] start_interval;
  delete[] end_interval;
  delete[] num_valid_spikes;
  return 0;

}
