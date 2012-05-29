/**************************************************************
Source file: phase_corr.cpp
Purpose: print the r value of the correlation between the phase and other factors: - ) instantaneous rate 
                                                                                   - ) speed 
Arguments: res clu phase [-x <px_per_cm>][-r <window_size_in_res>][-p <whl_file>][-c <list_cells>] [-i <intervals>][-s <sampling_rate_res>] [-w <res_samples_per_whl_sample>]

Compile:g++ -Wall -g -o phase_corr phase_corr.cpp ../../lib/libelectro.a
std::cout  cell_x r r*r z p 
Author:Kevin Allen
Date:14.03.2009
***************************************************************/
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
  // parce the arguments from the command line
  int num_arg_needed=3; // required
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];
  bool with_c_opt=false; // flag
  bool with_i_opt=false; // flag
  bool with_s_opt=false;
  bool with_r_opt=false;
  bool with_p_opt=false;
  bool with_x_opt=false;
  bool with_w_opt=false;
  string cell_file_name;
  string interval_file_name;
  string whl_file_name;
  int window_size_res_rate=0;
  int res_sampling_rate=20000;
  int px_per_cm = 12;
  int res_samples_per_whl_sample=512;
  int opt; // to get the option
  
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "w:x:p:r:s:c:i:")) != -1)
    {
      switch (opt)
	{
	case  'c': // cell list
	  {
	    with_c_opt=true;
	    cell_file_name=optarg;
	    break;
	  }
	case 'i': // intervals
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
	case 'p': // sPeed
	  {
	    with_p_opt=true;
	    whl_file_name=optarg;
	    break;
	  }
	case 'r':
	  {
	    with_r_opt=true;
	    window_size_res_rate=atoi(optarg);
	    break;
	  }
	case 'x':
	  {
	    with_x_opt=true;
	    px_per_cm=atoi(optarg);
	    break;
	  }
	case 'w':
	  {
	    with_w_opt=true;
	    res_samples_per_whl_sample=atoi(optarg);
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
	   << " [-c <file_cell_list>][-i <fileintervals>] [-s <sampling_rate_res>][-r <window_size_in_res_value>][-p <whl_file>][-x <px_per_cm>][-w <res_samples_per_whl_sample>] resfile clufile phase\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu jc24-1404-0405.the.1" << '\n';
      cerr << '\n';
      cerr <<"Option -c, then give the name of a file containing a list of cells\n";
      cerr <<"Option -i, then give the name of a file containing intervals\n";
      cerr <<"Option -s, then give the sampling rate for the res file\n";
      cerr <<"Option -r, output the correlation between phase and instantaneous rate, give the window size in res\n";
      cerr <<"Option -p, output the correlation between phase and speed \n";
      cerr <<"Option -x, then give the pixels per cm in whl_file\n";
      cerr <<"Option -w, then give the number of res samples per whl sample\n";
      cerr <<"file_cell_list is a list of clu ids with on integer per line\n"
	   <<"file_interval is a list of intervals with one interval per line, two integers seperated by space\n\n";
      cerr << "output: cellno r r*r n p\n\n";
      cerr << "you gave:\n";


      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }
  // get the required, non-option arguments
  string res_file_name = argv[optind];
  string clu_file_name =  argv[optind+1];
  string cycle_file_name = argv[optind+2];


  // check arg and options
  if (with_r_opt==true)
    { 
      if (window_size_res_rate%2 || window_size_res_rate<=0)
	{
	  cerr << prog_name << ": window_size_res_rate arg needs to be an even number larger than 0\n" << '\n';
	  return(1);
	}
    }

  if (with_r_opt == true && with_p_opt== true)
    {
      cerr << prog_name << ": need to use only one of the following two options.. -r -p\n";
      return(1);
    }
  if (with_r_opt == false && with_p_opt== false)
    {
      cerr << prog_name << ": need to use one of the following two options.. -r -p\n";
      return(1);
    }

  if (with_p_opt == true)
    {
      if (with_w_opt ==false)
	{
	  cerr << prog_name << ": need to specified -w (res_samples_per_whl_sample) when using -p\n";
	  return (1);
	}
      if (with_x_opt ==false)
	{
	  cerr << prog_name << ": need to specified -x (pixels_per_cm) when using -p\n";
	  return (1);
	}
    }



  
  // to get data form the files
  int num_cells = 0; // from the clu file first line
  int* res;
  double* phase;
  double* spike_vd; // speed or rate of spikes
  double* results;
  int results_per_cell=6; 
  int* clu;
  int* cells; // store the clu no for pairs

  int* cycle_1;
  int* cycle_2;
  int* cycle_3;
  int* cycle_4;
  int* cycle_5;
  int cycle_file_num_columns;

  int* start_interval; // store the values from the interval file
  int* end_interval;
  int* start_interval_index; // index of the first res value in the interval
  int* end_interval_index; // index of the last res value in the interval
  double* x_whl;
  double* y_whl;
  double* speed_whl;
  int look_back_max = 4; // for speed calculation
  int look_ahead_max = 4; // for speed calculation
  
  // to know number of lines in files
  int res_lines = 0;
  int clu_lines = 0;
  int cycle_lines = 0;
  int cell_lines = 0;
  int interval_lines = 0;
  int whl_lines = 0;
 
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

  ////////////////////////////////////////////////////////////
  ////   cycle file in memory                         /////
  ////////////////////////////////////////////////////////////
 if(! file_length(prog_name,cycle_file_name, cycle_lines))
   {
     delete[] res;
     delete[] clu;
     return 1;
   }
 if (! file_num_columns(prog_name,cycle_file_name,cycle_file_num_columns))
   {   
     delete[] res;
     delete[] clu;
   }
 if (cycle_file_num_columns!=2&& cycle_file_num_columns!=5)
   {
     cerr << prog_name << " need cycle files with 2 or 5 columns, not " << cycle_file_num_columns << '\n';
     delete[] res;
     delete[] clu;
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
	 delete[] cycle_1;
	 delete[] cycle_5;
	 return 1;
       }
     // make sure the intervals are sorted chronologically
     if(! check_interval_chronology(prog_name,cycle_lines,cycle_1,cycle_5))
       {
	 cerr << prog_name << ": problem with chronology of the cycles\n"
	      << "consider using sort to sort your intervals \n";
	 delete[] res;
	 delete[] clu;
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
	 delete[] cycle_1;
	 delete[] cycle_2;
	 delete[] cycle_3;
	 delete[] cycle_4;
	 delete[] cycle_5;
	 return 1;
       }
   } 
 

  ////////////////////////////////////////////////////////////
  //////////////// read the cell list file if needed//////////
  ////////////////////////////////////////////////////////////
  if (with_c_opt==true)
    {
      if(! file_length(prog_name,cell_file_name,cell_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cycle_1;
	  delete[] cycle_5;
	  if (cycle_file_num_columns==5)
	    {
	      delete[] cycle_2;
	      delete[] cycle_3;
	      delete[] cycle_4;
	    }
	  return 1;
	}
      cells = new  int[cell_lines];
      if(! read_one_column_file(prog_name,cell_file_name, cells, cell_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cycle_1;
	  delete[] cycle_5;
	  if (cycle_file_num_columns==5)
	    {
	      delete[] cycle_2;
	      delete[] cycle_3;
	      delete[] cycle_4;
	    }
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
	  delete[] cycle_1;
	  delete[] cycle_5;
	  if (cycle_file_num_columns==5)
	    {
	      delete[] cycle_2;
	      delete[] cycle_3;
	      delete[] cycle_4;
	    }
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
	  delete[] cells;
	  delete[] cycle_1;
	  delete[] cycle_5;
	  if (cycle_file_num_columns==5)
	    {
	      delete[] cycle_2;
	      delete[] cycle_3;
	      delete[] cycle_4;
	    }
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
      delete[] cycle_1;
      delete[] cycle_5;
      if (cycle_file_num_columns==5)
	{
	  delete[] cycle_2;
	  delete[] cycle_3;
	  delete[] cycle_4;
	}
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

  // set the res value of spikes outside the intervals to -1
  if (with_i_opt==true)
    {
      set_res_outside_interval_to_minus_one(interval_lines,
					    start_interval_index,
					    end_interval_index,
					    res_lines,
					    res);
    }
  
  ///////////////////////////////////////////////////////////////
  // get the phase of all the spikes                         ////
  ///////////////////////////////////////////////////////////////
  phase = new double [res_lines];
  if (cycle_file_num_columns==2)
    {
      spike_phase(prog_name,
		  cycle_1,
		  cycle_5,
		  cycle_lines,
		  res,
		  res_lines,
		  phase); // in deg
    }
  else
    {
      spike_phase(prog_name,
		  cycle_1,
		  cycle_2,
		  cycle_3,
		  cycle_4,
		  cycle_5,
		  cycle_lines,
		  res,
		  res_lines,
		  phase); // in deg
    }
  
  ////////////////////////////////////////////////////////
  /// get the spike vd for the correlation            ////
  ////////////////////////////////////////////////////////
  spike_vd = new double [res_lines];
  if (with_r_opt)
    {
      cerr << "sampling_rate: " << res_sampling_rate << " window_size: " <<window_size_res_rate << '\n';
     
      instantaneous_firing_rate(prog_name,
				res,
				clu,
				res_lines,
				window_size_res_rate,
				spike_vd,
				start_interval_index,
				end_interval_index,
				interval_lines,
				res_sampling_rate);
      
      


      

double max=0;
      for(int j = 0 ; j < res_lines; j++)
	{
	  if(spike_vd[j]>max)
	    {
	      max=spike_vd[j];
	    }
	}
      cerr << "max spike_vd: " << max  << '\n';


    }
  if (with_p_opt)
    {
      // read the whl file 
      if(! file_length(prog_name,whl_file_name,whl_lines))
	{
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] cycle_1;
	  delete[] cycle_5;
	  if (cycle_file_num_columns==5)
	    {
	      delete[] cycle_2;
	      delete[] cycle_3;
	      delete[] cycle_4;
	    }
	    delete[] phase;
	    delete[] spike_vd;
	    delete[] start_interval;
	    delete[] end_interval;
	    delete[] start_interval_index;
	    delete[] end_interval_index;
	    return 1;
	}
      x_whl = new double[whl_lines];
      y_whl = new double[whl_lines];
      speed_whl = new double [whl_lines];
      if(! read_two_columns_file(prog_name, whl_file_name, x_whl, y_whl, whl_lines))
	{
	
	  delete[] res;
	  delete[] clu;
	  delete[] cells;
	  delete[] cycle_1;
	  delete[] cycle_5;
	  if (cycle_file_num_columns==5)
	    {
	      delete[] cycle_2;
	      delete[] cycle_3;
	      delete[] cycle_4;
	    }
	  
	  delete[] phase;
	  delete[] spike_vd;
	  delete[] start_interval;
	  delete[] end_interval;
	  delete[] start_interval_index;
	  delete[] end_interval_index;
	  delete[] x_whl;
	  delete[] y_whl;
	  delete[] speed_whl;
	  return 1;
	}

      // get the speed
      speed_from_whl(x_whl,
		     y_whl,
		     speed_whl,
		     whl_lines,
		     look_back_max,
		     look_ahead_max,
		     px_per_cm,
		     res_sampling_rate, 
		     res_samples_per_whl_sample);
      // get the speed of spikes
      spike_position(prog_name,
		     speed_whl,
		     whl_lines,
		     res,
		     res_lines,
		     spike_vd,
		     res_samples_per_whl_sample,
		     start_interval,
		     end_interval,
		     interval_lines);
      delete[] x_whl;
      delete[] y_whl;
      delete[] speed_whl;
    }
  results= new double [cell_lines*results_per_cell];
  linear_circular_correlation_spikes(prog_name,
				     spike_vd, // linear data
				     phase,
				     clu, // clu id 
				     res_lines,
				     cells, // cell id
				     cell_lines,
				     -1.0,
				     results);

  
  
  for (int i = 0; i < cell_lines; i++)
    {
      cout << cells[i];
      for (int j = 0; j < 6; j++) // for r n z p min_x max_x
	{
	  cout << " " << results[(i*results_per_cell)+j] ;
	}
      cout << '\n';
    }
    
  
  ////////////////// free memory /////////////////////////////
  delete[] res;
  delete[] clu;
  delete[] cells;
  delete[] cycle_1;
  delete[] cycle_5;
    if (cycle_file_num_columns==5)
      {
	delete[] cycle_2;
	delete[] cycle_3;
	delete[] cycle_4;
      }
  delete[] phase;
  delete[] spike_vd;
  delete[] results;
  delete[] start_interval;
  delete[] end_interval;
  delete[] start_interval_index;
  delete[] end_interval_index;
  return 0;
}
