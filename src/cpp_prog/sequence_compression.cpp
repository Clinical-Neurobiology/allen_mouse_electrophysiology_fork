/**************************************************************
Copyright (C) 2011 Kevin Allen
sequence_compression
Purpose:look at sequence compression during field crossing
Author:Kevin Allen
Date:28.11.2011, happy birthday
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
  string prog_name=argv[0];
  int num_arg_needed=9;
  int non_opt_arguments; // given by the user
  string interval_file_name; // list of intervals
  double px_per_cm=6.0;
  double min_spikes_in_short_crosscorrelation=100;
  double smoothing_factor_short_crosscorrelation=5;

  double smoothing_factor_long_crosscorrelation=5;
  bool with_i_opt=false;
  bool with_o_opt=false;
  bool with_f_opt=false;
  bool with_l_opt=false;
  bool with_s_opt=false;
  int opt; // to get the option
  while ((opt=getopt(argc, argv, "i:p:oflsm:")) != -1)
    {
      switch (opt)
	{
	case 'i':
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
	  }
	case  'p':
	  {
	    px_per_cm=atof(optarg);
	    break;
	  }
	case  'm':
	  {
	    min_spikes_in_short_crosscorrelation=atof(optarg);
	    break;
	  }

	case  'o':
	  {
	    with_o_opt=true;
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
	case  's':
	  {
	    with_s_opt=true;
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
      cerr << prog_name<< " resfile clufile whl_file_lin field_list window_crosscorrelation_long_ms bins_crosscorrelation_long window_crosscorrelation_short_ms bins_crosscorrelation_short res_sampling_rate [-i <interval_file>][-p<px_per_cm>][-m<min_spikes_in_crosscorraltion>]" << "\n \n";
      cerr <<"Here is an example: "<< prog_name << " ka111-0101-0101.res ka111-0101-0101.clu whl_file_lin field_list 2000 50 200 20 20000" << '\n';
      cerr << '\n';
      cerr <<"option -i, then give a file with intervals\n";
      cerr <<"option -p, then give the number of pixels per cm for whl file\n";
      cerr <<"option -m, then give the minimum spikes in the crosscorrelation to be considered\n";
      cerr <<"option -o, then print the list of overlaping fields\n";
      cerr <<"option -f, will reverse the position of the field, because of running direction\n";
      cerr <<"option -l, will print the crosscorrelation for long interval\n";
      cerr <<"option -s,will print the crosscorrelation for short interval\n";
      cerr <<"field_cell_list is a list of clu ids with on integer per line\n";
      cerr << "output:\n\n";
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
  string field_file_name;
  int crosscorrelation_long_ms;
  int num_bins_crosscorrelation_long;
  int crosscorrelation_short_ms;
  int num_bins_crosscorrelation_short;
  int res_sampling_rate;
  res_file_name = argv[optind];
  clu_file_name = argv[optind+1];
  whl_file_name = argv[optind+2];
  field_file_name= argv[optind+3];
  sscanf(argv[optind+4], "%d", &crosscorrelation_long_ms);    
  sscanf(argv[optind+5], "%d", &num_bins_crosscorrelation_long);    
  sscanf(argv[optind+6], "%d", &crosscorrelation_short_ms);    
  sscanf(argv[optind+7], "%d", &num_bins_crosscorrelation_short);    
  sscanf(argv[optind+8], "%d", &res_sampling_rate);
  // pointers to array for the data of the files
  int* res;
  int* clu;
  double* x_whl;
  int* cells; 
  double* low_lim;
  double* peak_loc;
  double* high_lim;
  int* start_interval;
  int* end_interval;
  int* start_interval_index;
  int* end_interval_index;
  double* all_long_histo;
  double* one_long_histo;
  double* all_short_histo;
  double* one_short_histo;
  int window_size_res_long;
  int window_size_res_short;
  double* num_spikes_in_long_histo;
  double* num_spikes_in_short_histo;
  double* peak_crosscorrelation_long_ms;
  double* peak_crosscorrelation_short_ms;
  
  double* x_spike; // position of spikes
  int num_cells; // from clu file
  // to know how many lines there are in each file
  int res_lines = 0;
  int clu_lines = 0;
  int whl_lines = 0;
  int field_lines = 0;
  int interval_lines=0;
   
  // pointers to arrays to store the different maps
  int res_samples_per_whl_sample=512; // relative to res sampling
  
  int num_pairs;
  int* f1;
  int* f2;
  double* low_lim_f1;
  double* low_lim_f2;
  double* high_lim_f1;
  double* high_lim_f2;
  double* peak_loc_f1;
  double* peak_loc_f2;
  double* peak_distance;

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
  //////////////// read the field list file //////////
  ////////////////////////////////////////////////////////////
  if(! file_length(prog_name,field_file_name, field_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] x_whl;
	  return 1;
	}
  
  cells = new  int[field_lines];
  low_lim = new double[field_lines];
  peak_loc = new double[field_lines];
  high_lim = new double[field_lines];
 

  if(! read_four_columns_file(prog_name, field_file_name, cells,low_lim,peak_loc,high_lim, field_lines))
    {
      delete[] res;
      delete[] clu;
      delete[] x_whl;
      delete[] cells;
      delete[] low_lim;
      delete[] high_lim;
      delete[] peak_loc;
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
	  delete[] x_whl;
	  delete[] cells;
	  delete[] low_lim;
	  delete[] high_lim;
	  delete[] peak_loc;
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
	  delete[] low_lim;
	  delete[] high_lim;
	  delete[] peak_loc;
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
      delete[] x_whl;
      delete[] cells;
      delete[] low_lim;
      delete[] high_lim;
      delete[] peak_loc;
      delete[] start_interval;
      delete[] end_interval;
      return 1;
    }
  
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
 

  ////////////////////// //////////////////////////////////////////////////////////
  ///          get the x and y position of every spikes  ///          
  ////////////////////////////////////////////////////////////////////////////////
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



  ////////////////////////////////////////////////////////////////////
  //// get the number of overlapping fields ///
  ///////////////////////////////////////////////////////////////////
  num_pairs=num_overlapping_fields(prog_name, cells, low_lim, peak_loc, high_lim, field_lines);
  
  if (num_pairs<1)
    {
      delete[] res;
      delete[] clu;
      delete[] x_whl;
      delete[] cells;
      delete[] low_lim;
      delete[] high_lim;
      delete[] peak_loc;
      delete[] start_interval;
      delete[] end_interval;
      delete[] start_interval_index;
      delete[] end_interval_index;
      delete[] x_spike;
      return 0;
    }

  f1=new int[num_pairs];
  f2=new int[num_pairs];
  low_lim_f1=new double[num_pairs];
  low_lim_f2=new double[num_pairs];
  peak_loc_f1=new double[num_pairs];
  peak_loc_f2=new double[num_pairs];
  high_lim_f1=new double[num_pairs];
  high_lim_f2=new double[num_pairs];
  peak_distance=new double[num_pairs];
  num_spikes_in_long_histo = new double[num_pairs];
  num_spikes_in_short_histo = new double[num_pairs];
  peak_crosscorrelation_long_ms= new double[num_pairs];
  peak_crosscorrelation_short_ms= new double[num_pairs] ;
  all_long_histo=new double[num_pairs*num_bins_crosscorrelation_long];
  all_short_histo=new double[num_pairs*num_bins_crosscorrelation_short];
  window_size_res_long=(int)(crosscorrelation_long_ms*(double)res_sampling_rate/1000);
  window_size_res_short=(int)(crosscorrelation_short_ms*(double)res_sampling_rate/1000);
  
  // get the list of overlapping fields
  overlapping_fields(prog_name, cells, low_lim, peak_loc, high_lim, field_lines, f1,f2,low_lim_f1, low_lim_f2, peak_loc_f1, peak_loc_f2, high_lim_f1, high_lim_f2);
  
  // get the peak distance in cm
  if (with_f_opt==false) // if require swap the distance, usually because of running direction
    {
      peak_distance_cm(prog_name, peak_loc_f1, peak_loc_f2, px_per_cm,peak_distance,num_pairs);
    }
  else
    {
      peak_distance_cm(prog_name, peak_loc_f2, peak_loc_f1, px_per_cm,peak_distance,num_pairs);
    }
  
  // make a crosscorrelation at small time scale, using only spikes within the fields
  crosscorrelation_in_field(clu, res,x_spike, res_lines, 
			    all_short_histo, num_bins_crosscorrelation_short, window_size_res_short, 
			    start_interval_index, end_interval_index, interval_lines,
			    f1,f2,low_lim_f1, low_lim_f2,high_lim_f1, high_lim_f2,num_pairs);
  
 
  // make a crosscorrelation at long time scale, using only spikes within the fields
  crosscorrelation_in_field(clu, res,x_spike, res_lines, 
			    all_long_histo, num_bins_crosscorrelation_long, window_size_res_long, 
			    start_interval_index, end_interval_index, interval_lines,
			    f1,f2,low_lim_f1, low_lim_f2,high_lim_f1, high_lim_f2,num_pairs);
 
  // get the number of spikes in the short crosscorrelation, 
  // smooth the histogram
  // get the peak time in crosscorrelation
  for(int i = 0; i < num_pairs; i++)
    {
      one_short_histo=all_short_histo+num_bins_crosscorrelation_short*i;
      num_spikes_in_short_histo[i]=sum(num_bins_crosscorrelation_short, one_short_histo,-1.0);
      smooth_double_gaussian(prog_name,one_short_histo, num_bins_crosscorrelation_short,smoothing_factor_short_crosscorrelation, -1.0);
      peak_crosscorrelation_short_ms[i]=
	(find_max_index(num_bins_crosscorrelation_short,one_short_histo)-(num_bins_crosscorrelation_short/2)+0.5)*
	(crosscorrelation_short_ms/num_bins_crosscorrelation_short);
    }
  for(int i = 0; i < num_pairs; i++)
    {
      one_long_histo=all_long_histo+num_bins_crosscorrelation_long*i;
      num_spikes_in_long_histo[i]=sum(num_bins_crosscorrelation_long, one_long_histo,-1.0);
      smooth_double_gaussian(prog_name,one_long_histo, num_bins_crosscorrelation_long,smoothing_factor_long_crosscorrelation, -1.0);
      peak_crosscorrelation_long_ms[i]= 
	(find_max_index(num_bins_crosscorrelation_long,one_long_histo)-(num_bins_crosscorrelation_long/2)+0.5)*
	(crosscorrelation_long_ms/num_bins_crosscorrelation_long);
    }

  if(with_o_opt)
    {
      // print the overlapping fields with enough spikes in the crosscorrelation
      for (int i = 0; i < num_pairs; i++)
	{
	  if(num_spikes_in_short_histo[i]>=min_spikes_in_short_crosscorrelation)
	    {
	      cout << low_lim_f1[i] << " " << peak_loc_f1[i] << " "  <<  high_lim_f1[i] << " "
		   << low_lim_f2[i] << " " << peak_loc_f2[i] << " "<< high_lim_f2[i] << " "
		   << peak_distance[i] << " " 
		   << num_spikes_in_short_histo[i] << " " 
		   << num_spikes_in_long_histo[i] << " " 
		   << peak_crosscorrelation_short_ms[i] << " " 
		   << peak_crosscorrelation_long_ms[i] << "\n";
	    }
	}
    }
  if(with_s_opt)
    {
      for(int i = 0; i < num_pairs; i++)
	{
	  if(num_spikes_in_short_histo[i]>=min_spikes_in_short_crosscorrelation)
	    {
	      one_short_histo=all_short_histo+num_bins_crosscorrelation_short*i;
	      for (int j = 0; j < num_bins_crosscorrelation_short;j++)
		{
		  cout << f1[i] << "_" <<low_lim_f1[i] << " " <<  f2[i] << "_" << low_lim_f2[i] << " " << j << " " <<  one_short_histo[j]  << '\n';
		}
	    }
	}
    }

  if(with_l_opt)
    {
      for(int i = 0; i < num_pairs; i++)
	{
	  if(num_spikes_in_short_histo[i]>=min_spikes_in_short_crosscorrelation)
	    {
	      
	      one_long_histo=all_long_histo+num_bins_crosscorrelation_long*i;
	      for (int j = 0; j < num_bins_crosscorrelation_long;j++)
		{
		  cout << f1[i] << "_" <<low_lim_f1[i] << " " <<  f2[i] << "_" << low_lim_f2[i] << " " << j << " " <<  one_long_histo[j]  << '\n';
		}
	    }
	}
    }
  
  // free allocated memory
  delete[] res;
  delete[] clu;
  delete[] x_whl;
  delete[] cells;
  delete[] low_lim;
  delete[] high_lim;
  delete[] peak_loc;
  delete[] start_interval;
  delete[] end_interval;
  delete[] start_interval_index;
  delete[] end_interval_index;
   
  delete[] x_spike;
  delete[] f1;
  delete[] f2;
  delete[] low_lim_f1;
  delete[] low_lim_f2;
  delete[] peak_loc_f1;
  delete[] peak_loc_f2;
  delete[] high_lim_f1;
  delete[] high_lim_f2;
  delete[] peak_distance;
  delete[] all_long_histo;
  delete[] all_short_histo;
  delete[] num_spikes_in_long_histo;
  delete[] num_spikes_in_short_histo;
  delete[] peak_crosscorrelation_long_ms;
  delete[] peak_crosscorrelation_short_ms;

  return 0;
}
