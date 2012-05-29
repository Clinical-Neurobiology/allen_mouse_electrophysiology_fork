/**************************************************************
instantaneous_firing_rate_speedcorrelation.cpp
Purpose: print the correlation between instantaneous firing rate and speed for cells
Arguments: res clu whl window_ms sampling_rate px_per_cm [-c <list_cells>] [-i <intervals>] 
std::cout  cell_id correlation_coefficient
Author:Kevin Allen
Date:18.10.2011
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
  // parce the arguments from the command line
  int num_arg_needed=6; // required
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];
  bool with_i_opt=false; // flag
  bool with_c_opt=false;
  string interval_file_name;
  string cell_file_name; // list of cells
  int opt; // to get the option
  // gnu getopt function to get the options 
  while ((opt=getopt(argc, argv, "c:i:")) != -1)
    {
      switch (opt)
	{
	case 'i':
	  {
	    with_i_opt=true;
	    interval_file_name=optarg;
	    break;
 	  }
	case 'c':
	  {
	    with_c_opt=true;
	    cell_file_name=optarg;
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
      cerr << "Usage for " << prog_name << " is \n";
      cerr << prog_name
	   << " res clu whl window_ms sampling_rate px_per_cm [-i <intervals>] [-c <cell_list>]\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.res jc24-1404-0405.clu whl cells 100 20000 5.9" << '\n';
      cerr << '\n';
      cerr <<"option -i, then give the name of a file containing intervals\n";
      cerr <<"option -c, then give the name of a file containing a list of cells\n";
      cerr << "output: cell correlation_coefficient\n\n";
      cerr << "you gave " << argc << " arguments:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
	return (1);
    }
  // get the required, non-option arguments
  string res_file_name = argv[optind];
  string clu_file_name =  argv[optind+1];
  string whl_file_name =  argv[optind+2];
  int window_size_ms, window_size_res;
  int res_sampling_rate;
  double px_per_cm;
  sscanf(argv[optind+3], "%d", &window_size_ms);
  sscanf(argv[optind+4], "%d", &res_sampling_rate);
  sscanf(argv[optind+5], "%lf", &px_per_cm);
  window_size_res=window_size_ms*res_sampling_rate/1000;
  
  // to get data form the files
  int* res;
  int* clu;
  int* cells;
  double* x_whl;
  double* y_whl;
  double* speed;
  int* start_interval; // store the values from the interval file
  int* end_interval;
  int* start_interval_index; // index of the first res value in the interval
  int* end_interval_index; // index of the last res value in the interval
  // to know number of lines in files
  int res_lines = 0;
  int clu_lines = 0;
  int cell_lines = 0;
  int whl_lines = 0;
  int interval_lines = 0;
  int num_cells;// from clu file
  double* instantaneous_fr;
  double* instantaneous_fr_one_cell;
  double* instantaneous_speed;
  double correlation_coefficient;
  int number_windows;
  int number_valid_windows;
  int number_valid_windows_speed;
  
  int target_cell;
  int look_back_max_for_speed=10;
  int res_samples_per_whl_sample=512;  
  double smoothing_factor;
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
	 delete[] cells;
	 delete[] x_whl;
	 delete[] y_whl;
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
     end_interval[0] = res[res_lines-1] + 1; // get the largest res value + 1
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
 if(! res_index_for_intervals(prog_name, 
			      interval_lines,
			      start_interval,
			      end_interval, 
			      res_lines, 
			      res,
			      start_interval_index,
			      end_interval_index))
   {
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
 
 number_windows=(find_max(res_lines,res)/window_size_res); // size of array, use maximum possible size
 if(find_max(res_lines,res)%window_size_res!=0)
   {number_windows++;}
 if (number_windows <1)
    {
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
 
 instantaneous_fr= new double [number_windows*cell_lines];
 instantaneous_speed= new double [number_windows];
 set_array_to_value(instantaneous_fr, number_windows*cell_lines,0.0);
 
 // get the number of spikes per window
 number_spikes_per_cell_in_windows(prog_name,
				   res,
				   clu,
				   res_lines,
				   window_size_res,
				   cells,
				   cell_lines,
				   instantaneous_fr,
				   number_windows*cell_lines, // size of instantaneous_fr array
				   start_interval_index,
				   end_interval_index,
				   interval_lines,
				   number_valid_windows); // number of windows to consider when doing correlation

 // get the speed from whl file
 speed = new double [whl_lines];
 speed_from_whl(x_whl,
		y_whl,
		speed,
		whl_lines,
		look_back_max_for_speed,
		look_back_max_for_speed,
		px_per_cm,
		res_sampling_rate,
		res_samples_per_whl_sample);

 // smooth the speed with a sd //
 smoothing_factor=(double)window_size_res/res_samples_per_whl_sample/2; // smoothing SD is equal to half the window size
 smooth_double_gaussian(prog_name,speed,whl_lines, smoothing_factor,-1.0);
 
 // get the speed of the animal for each window
 speed_in_windows(prog_name,
		  window_size_res,
		  speed,
		  whl_lines,
		  instantaneous_speed;
		  number_windows,
		  start_interval,
		  end_interval,
		  interval_lines,
		  number_valid_windows_speed); // number of windows to consider when doing correlation
 

 if(number_valid_windows!=number_valid_windows_speed)
   {
     cerr <<prog_name <<": problem with number_valid_windows and number_valid_windows_speed\n"
	  << "they should be equals but are set to " << number_valid_windows << " and " << number_valid_windows_speed << '\n';
     return 1;
   }

 
 for (int i = 0; i < cell_lines; i++)
   {
     target_cell=cells[i];
     instantaneous_fr_one_cell=instantaneous_fr+(number_windows*i);
     correlation_coefficient=correlation (prog_name, instantaneous_fr_one_cell,instantaneous_speed, number_valid_windows, -1);
     cout << target_cell << " " << correlation_coefficient << '\n';
   }
 



  ////////////////// free memory /////////////////////////////
 delete[] res;
 delete[] clu;
 delete[] cells;
 delete[] x_whl;
 delete[] y_whl;
 delete[] start_interval;
 delete[] end_interval;
 delete[] start_interval_index;
 delete[] end_interval_index;
 delete[] instantaneous_fr;
 delete[] instantaneous_speed;
 delete[] speed;
 return 0;
}
