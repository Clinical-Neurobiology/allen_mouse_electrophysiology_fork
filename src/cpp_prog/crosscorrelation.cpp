/**************************************************************
Copyright (C) 2010 Kevin Allen
crosscorrelation.cpp
Purpose: print the histogram data for the crosscorrelation of pairs of cells        
Arguments: progname [-i <file_interval>] [-c <pair_file>] [-p][-n][-s sampling_rate] res clu window_size num_bins
Compile:g++ -Wall -g -o crosscorrelation crosscorrelation.cpp ../../lib/libelectro.a
std::cout  cell1-cell2 time count
Author:Kevin Allen
Date: 13-09-2008
***************************************************************/
#include <string>
#include <stdio.h>
#include <stdlib.h>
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
  // parce the arguments from the command line
  int num_arg_needed=4;
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];
  bool with_i_opt=false;
  bool with_c_opt=false;
  bool with_p_opt=false;
  bool with_n_opt=false;
  bool with_s_opt=false; // flag
  bool with_m_opt=false;
  bool with_b_opt=false;
  int sampling_rate=20000;
  double smooth=3;
  string interval_file_name;
  string pair_file_name;
  double burst_length_ms;
  int opt; // to get the option  
  while ((opt=getopt(argc, argv, "i:c:pns:m:b:")) != -1)
    {
      switch (opt)
	{
	case 'b':
	  {
	    with_b_opt=true;
	    burst_length_ms=atof(optarg);
	    break;
	  }

	case 'i':
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
	  }
	case 'c':
	  {
	    with_c_opt=true;
	    pair_file_name=optarg;
	    break;
	  }
	case 'p':
	  {
	    with_p_opt=true;
	    break;
	  }
	case 'n':
	  {
	    with_n_opt=true;
	    break;
	  }
	case 's':
	  {
	    with_s_opt=true;
	    sampling_rate=atoi(optarg);
	    break;
	  }
	case 'm': // smooth the output
	  {
	    with_m_opt=true;
	    smooth=atof(optarg);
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
      cerr << prog_name<< " [-i <fileintervals>] [-c <pairfilename>][-p] resfile clufile window_size_in_res_value number_of_bins\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu 2000 40" << '\n';
      cerr << '\n';
      cerr <<"Option -i, give the name of a file with intervals\n";
      cerr <<"Option -c, give the name of a file with pairs of cells\n";
      cerr <<"Option -p, will output the probability\n";
      cerr <<"Option -n, will normalized the output to 1\n";
      cerr <<"Option -s, use ms instead of res_values for arg 3 and for the output, give the sampling rate\n";
      cerr <<"Option -m, will smooth the output with Gaussian filter, give std\n";
      cerr <<"Option -b, will do the probability crosscorrelation for the first, second and third spike in a burst. Give the length of the burst in ms as argument\n"; 
      cerr <<"file_interfal is a list of intervals with one interval per line, two integers seperated by space\n";
      cerr <<"cell_pair_file should be one pair per line with space between clu no" << '\n';
      cerr << "output: cell1-cell2 time count" << '\n';
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
	return (1);
    }
  int window; // res size of the cofiring window
  int data_point;
  string res_file_name = argv[optind];
  string clu_file_name =  argv[optind+1];
  sscanf(argv[optind+2], "%d", &window);
  if (with_s_opt==true)
    {// transform arg 3 from ms to res value
      window=(int)((double)window*(double)sampling_rate/1000);
    }
  sscanf(argv[optind+3], "%d", &data_point);
  if (data_point%2)
    {
      cerr << prog_name << ":num_bins arg needs to be an even number" << '\n';
      return(1);
    }
  if (window<=0)
    {
      cerr << prog_name << ": window_size_res should be larger than 0\n";
      return 1; 
    }
  int* res;
  int* clu;
  int* pair1; // store the clu no for pairs (from the file)
  int* pair2; // store the clu no for pairs
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int* start_interval_index; // index of the first res value in the interval
  int* end_interval_index; // index of the last res value in the interval
  int res_lines = 0;
  int clu_lines = 0;
  int pair_lines = 0;
  int interval_lines = 0;
  int num_cells=0; // from clu file
  double* histo; // for all the histogram
  double* probability_histo;
  double* one_histo; // ptr to one histogram
  double* one_probability_histo;
  double* normal_histo;
  int min;
  int max;
  int histo_size;
  double interval;
  int max_spikes_in_burst=4;
  int *rank_in_burst;
  int burst_length_res_value=(int)(double)burst_length_ms*(double)sampling_rate/1000;
  if (with_b_opt==true)
    {
      if(with_p_opt==true)
	{
	  cerr << prog_name << ": you should not use -p with -b\n";
	  return 1;
	}
      if(with_n_opt==true)
	{
	  cerr << prog_name << ": you should not use -n with -b\n";
	  return 1;
	}
    }


  ////////////////////////////////////////////
  //////////////// read the res file//////////
  ////////////////////////////////////////////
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
  // check chronology in res data //
  if(! check_data_chronology(prog_name, res, res_lines))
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
 ///////////////////////////////////////////////
 //////////////// read the pair file////////////
 ///////////////////////////////////////////////

 if(with_c_opt==true)
   {
     if(! file_length(prog_name,pair_file_name, pair_lines))
       {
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
 ////////////////////////////////////////////////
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
	  return 1;
	}
      // get the data in the array res_data
      start_interval = new  int[interval_lines];
      end_interval = new int [interval_lines];
      if(! read_two_columns_file(prog_name, interval_file_name, start_interval, end_interval, interval_lines))
	{
	  delete[] res;
	  delete[] clu;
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
      end_interval[0] = res[res_lines-1] + 1; // get the largest value in the res file
      
    }
  if(! check_interval_chronology(prog_name,interval_lines,start_interval,end_interval))
    {
      cerr << prog_name <<  ": problem with interval chronology\n";
      delete[] res;
      delete[] clu;
      delete[] pair1;
      delete[] pair2;
      delete[] start_interval;
      delete[] end_interval;
      return 1;
    }

  // get the index in the res file for the beginning and end of interval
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
  ////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////////
  //// for each pair of cells, create an histogram for cofiring //
  ////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////////

  min = 0 - window/2;
  max = 0 + window/2;
  histo_size = data_point*pair_lines;
  interval = (double)(max - min)/data_point;
  if( with_s_opt==true)
    {
      // transform from res to ms for printing
      interval = (double)interval/sampling_rate*1000;
      min=(int)(min/(double)sampling_rate*1000);
      max=(int)(max/(double)sampling_rate*1000);
    }
  if (with_p_opt==false && with_b_opt==false)
    {
      histo = new double [histo_size];
      for (int i = 0; i < pair_lines; i++)
	{

	  /// for every pair find the cofiring events
	  one_histo=histo + (data_point*i);
	  cerr << "calculate histogram " << interval_lines << " " << start_interval_index[0] << " " << end_interval_index[0] << "\n";
	  crosscorrelation(pair1[i], // cell of interest1
			   pair2[i], // cell of interest2
			   clu,  
			   res, 
			   res_lines,
			   one_histo, // pointer to one histogram
			   data_point, // histo_size
			   window, // size of the window_size in res value
			   start_interval_index,
			   end_interval_index,
			   interval_lines);
	  // smooth the histogram if needed
	  if (with_m_opt==true)
	    {
	      smooth_double_gaussian(prog_name,one_histo,data_point,smooth,-1);
	    }
	  if (with_n_opt==true)
	    {
	      normal_histo = new double [data_point];
	      normalization_histogram(one_histo,normal_histo,data_point);
	      //print the results for that pair
	      for(int j = 0; j < data_point; j++)
		{
		  cout << pair1[i] << " " << pair2[i] << " " 
		       << min + (interval*j) << " " <<  normal_histo[j] 
		       << '\n';
		}
	      delete[] normal_histo;
	    }
	  if (with_n_opt==false)
	    {
	      //print the results for that pair
	      for(int j = 0; j < data_point; j++)
		{
		  cout << pair1[i] << " " << pair2[i] << " " 
		       << min + (interval*j) << " " <<  one_histo[j] 
		       << '\n';
		}
	    }
	}
      delete[] histo;
    }
  if (with_p_opt==true)
    {
      probability_histo = new double [histo_size];
      for (int i = 0; i < pair_lines; i++)
	{
	  /// for every pair find the cofiring events
	  one_probability_histo=probability_histo + (data_point*i);
	  probability_crosscorrelation(pair1[i], // cell of interest1
				       pair2[i], // cell of interest2
				       clu,  
				       res, 
				       res_lines,
				       one_probability_histo, // pointer to one histogram
				       data_point, // histo_size
				       window, // size of the window_size in res value
				       start_interval_index,
				       end_interval_index,
				       interval_lines);
	  // smooth the histogram if needed
	  if (with_m_opt==true)
	    {
	      smooth_double_gaussian(prog_name,one_probability_histo,data_point,smooth,-1);
	    }

	  if (with_n_opt==true)
	    {
	      normal_histo = new double [data_point];
	      normalization_histogram(one_probability_histo,normal_histo,data_point);
	      //print the results for that pair
	      for(int j = 0; j < data_point; j++)
		{
		  cout << pair1[i] << " " << pair2[i] << " " 
		       << min + (interval*j) << " " <<  normal_histo[j] 
		       << '\n';
		}
	      delete[] normal_histo;
	    }
	  if (with_n_opt==false)
	    {
	      //print the results for that pair
	      for(int j = 0; j < data_point; j++)
		{
		  cout << pair1[i] << " " << pair2[i] << " " 
		       << min + (interval*j) << " " <<  one_probability_histo[j] 
		       << '\n';
		}
	    }
	}
      delete[] probability_histo;
    }   
  if (with_b_opt==true)
    {
      probability_histo = new double [histo_size]; // for the histogram
      rank_in_burst = new int [res_lines]; // to label spikes as first, second third .. in the burst
      
      // give a rank to each spike
      spike_rank_in_burst(clu,res,res_lines, rank_in_burst,burst_length_res_value);
    
      /*
      for(int i = 0; i < res_lines; i++)
	{
	  cout <<clu[i] << " " << res[i] << " " << rank_in_burst[i] << '\n';
	}
      */
      
      for (int i = 0; i < pair_lines; i++)
	{
	  for (int k =1; k < max_spikes_in_burst; k++) // start to 1 as first spike of burst
	    {
	      
	      /// for every pair find the cofiring events
	      one_probability_histo=probability_histo + (data_point*i);
	      probability_crosscorrelation_rank(pair1[i],
						pair2[i],
						clu,
						res,
						res_lines,
						k,
						rank_in_burst,
						one_probability_histo, // pointer to one histogram
						data_point, // histo_size
						window, // size of the window_size in res value
						start_interval_index,
						end_interval_index,
						interval_lines);
	      // smooth the histogram if needed
	      if (with_m_opt==true)
		{
		  smooth_double_gaussian(prog_name,one_probability_histo,data_point,smooth,-1);
		}
	      //print the results for that pair
	      for(int j = 0; j < data_point; j++)
		{
		  cout << k << " " << pair1[i] << " " << pair2[i] << " " 
		       << min + (interval*j) << " " <<  one_probability_histo[j] 
		       << '\n';
		}
	    }
	}
      delete[] probability_histo;
      delete[] rank_in_burst;
    }
  ////////////////// free memory /////////////////////////////
  delete[] res;
  delete[] clu;
  delete[] pair1;
  delete[] pair2;
  delete[] start_interval;
  delete[] end_interval;
  delete[] start_interval_index;
  delete[] end_interval_index;
  return 0;
}
