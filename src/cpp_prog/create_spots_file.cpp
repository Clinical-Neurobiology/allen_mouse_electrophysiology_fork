
/***************************************************************
prog_name: create_spots_file
purpose:read a trk file to get the x and y for each frame captured, interpolate missiong points for small missing seg of 10 frames
output:x y
argument:trk_file_name [-x x_index] [-y y_index] [-m interpolation_max ] [-d data_point_per_sample_in_trk]
compile:g++ -Wall -g -o create_spots_file create_spots_file.cpp
author:Kevin Allen
***************************************************************/
#include <iostream>
#include <string>
#include <fstream>
#include <assert.h>
#include <cstdlib>
#include <unistd.h>
#include "../../config.h"
using namespace std;
void interpolate_data(int num_samples, int* array_x, int* array_y, int max_inter);
////////////////////////////////////////////////////////////////
// main function
////////////////////////////////////////////////////////////////
int main(int argc, char *argv[])
{
  string prog_name=argv[0];
  bool with_x_index= false;
  bool with_y_index=false;
  bool with_max_interpolation=false;
  bool with_data_point=false;
  int num_arg_needed=1;
  int non_opt_arguments; // given by the user
  int x_index_opt;
  int y_index_opt;
  int max_interpolation_opt;
  int data_point_opt;
  int opt; // to get the option

  while ((opt=getopt(argc, argv, "x:y:m:d:")) != -1)
    {
      switch (opt)
	{
	case  'x':
	  {
	    with_x_index=true;
	    x_index_opt=atoi(optarg);
	    break;
	  }
	case  'y':
	  {
	    with_y_index=true;
	    y_index_opt=atoi(optarg);
	    break;
	  }
	case  'm':
	  {
	    with_max_interpolation=true;
	    max_interpolation_opt=atoi(optarg);
	    break;
	  }

	case  'd':
	  {
	    with_data_point=true;
	    data_point_opt=atoi(optarg);
	    break;
	  }

	default : 
	  {
	    return 1;
	  }  
	}
    }
  non_opt_arguments=argc-optind; // number of non-option argument required
  if (non_opt_arguments !=  num_arg_needed)
    {
      cerr << '\n';
      cerr << prog_name << ", " << PACKAGE_NAME << ": " << PACKAGE_VERSION << "\n" << PACKAGE_COPYRIGHT << "\n\n";
      cerr << "Usage for " << prog_name << " is \n";
      cerr << prog_name << " trkfilename "
	   << "[-x x_index] [-y y_index] [-m max_interpolation_distance] [-d data_point_per_sample_in_trk_file]"
	   << "\n ";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.trk" << '\n';
      cerr <<"Option -x: index of x value in trk files, default 11\n";
      cerr <<"Option -y: index of y value in trk files, default 12\n";
      cerr <<"Option -m: maximum distance for interpolation of missing data, default 10\n";
      cerr <<"Option -d: data point per sample in trk file, default 21\n";
      cerr << '\n';
      return (1);
    }

  string trk_file_name =argv[optind];
  ifstream trk_file;  
  int *data;
  int* x; // store data from trk file
  int* y; // store data form trk file
  
  int max_series_error = 0;
  int series_error = 0;
  int length = 0; // length of the file in byte
  
  int data_index_x;
  int data_index_y;
  int int_per_sample;
  int max_interpolation;

  // get the option in varialbes used in the program
  if( with_x_index==true)
    {data_index_x=x_index_opt;}
  else 
    {data_index_x=11;} // default value
  if( with_y_index==true)
    {data_index_y=y_index_opt;}
  else 
    {data_index_y=12;} // default value
  if (with_max_interpolation==true)
    {max_interpolation= max_interpolation_opt;}
  else
    { max_interpolation=10;} // default value
  if (with_data_point==true)
    {int_per_sample = data_point_opt;}
  else
    {int_per_sample = 21;} // default value
  int num_samples = 0;
  int num_errors = 0;
  float percent_error = 0;

  trk_file.open(trk_file_name.c_str(), std::ios::in | std::ios::binary);
  if (trk_file.fail())
    {
      std::cerr << prog_name << ": unable to open the file: " << trk_file_name << '\n';
      return(1);
    }
  trk_file.seekg (0, ios::end);
  length = trk_file.tellg(); 
  trk_file.seekg (0, ios::beg);
  num_samples = length/(int_per_sample * 4);
  data = new int[length]; // store the data from the trk file, divided by 4 since an int is 4 bytes
  x = new int [num_samples];  	// store the x 
  y = new int [num_samples]; 	// store the y
  // read the file into the array data
  trk_file.read((char*)data, length);
  if (trk_file.bad())
    {
      cerr << prog_name << ": unable to read " << trk_file_name << '\n'; 
      return(1);
    }
  trk_file.close();
  
  // extract x and y position
  for (int i = 0; i < num_samples; i++)
    {
      x[i] = data[(int_per_sample * i) + data_index_x];
      y[i] = data[(int_per_sample * i) + data_index_y];
      if (x[i] == -1)
	{
	  num_errors++;
	  series_error++;
	  if (series_error > max_series_error)
	    {
	      max_series_error = series_error;
	    }
	}
      else
	{
	  series_error = 0;
	}
    } 
  percent_error =(float)num_errors/num_samples*100;
  cerr << "longest series of -1 in "
       << trk_file_name << ": "
       << max_series_error
       << '\n';
  cerr << "percentage at -1 in "
       << trk_file_name << ": " 
       << percent_error
       << '\n';
  
  
  delete[] data; // free memory
  data = NULL;
  for (int i = 0; i < num_samples; i++) // to make sure both are invalid
    {
      if (x[i] == -1 || y[i] == -1)
	{
	  x[i]= -1;
	  y[i]= -1;
	}
    }
  // smooth the data if you want 
  interpolate_data(num_samples, x, y, max_interpolation);
  // output the data 
  for (int i = 0; i < num_samples; i++)
    {
      cout << x[i] << '\t' << y[i] << '\n';
    }
  delete[] x;
  delete[] y;
  x = NULL;
  y = NULL;
  return(0);
}
////////////////////////////////////////////////////////////////////
//		interpolating function				////
//////////////////////////////////////////////////////////////////////
void interpolate_data(int num_samples, int* array_x, int* array_y, int max_interpolation)
{
  int valid_x_after;
  int valid_y_after;
  int valid_x_before;
  int valid_y_before;
  int go_backward;
  int go_forward;
  for(int i = 0; i < num_samples; i++)
    {
      if (array_x[i] == -1)
	{
	  int j = i;
	  // to be interpolated, it needs a valid before and after
	  if (( i > 0) && ( i < num_samples -1)) // not first or last
	    {
	      go_backward=0;
	      go_forward=0;
	      j = i;
	      // search for valid previous sample
	      while ((j>0) && (array_x[j] == -1) && (go_backward <= max_interpolation))
		{
		  j--;
		  go_backward++;
		} 
	  
	      valid_x_before = array_x[j];
	      valid_y_before = array_y[j];
	      j = i;
	      // search for  valid next sample
	      while ((j<num_samples-1) && (array_x[j] == -1) && (go_backward <= max_interpolation))
		{
		  j++;
		  go_forward++;
		}
	      valid_x_after = array_x[j];
	      valid_y_after = array_y[j];
	      
	      // if found a valid after and before
	      if ((valid_x_after != -1) && (valid_x_before != -1) && (valid_y_after != -1) && (valid_y_before != -1))	
		{
		  if ((go_forward + go_backward) < max_interpolation)  // check for the max length of extrapolation
		    {
		      array_x[i]= valid_x_before+ ((valid_x_after-valid_x_before)/(go_forward+go_backward)*go_backward );
		      array_y[i]= valid_y_before+ ((valid_y_after-valid_y_before)/(go_forward+go_backward)*go_backward );
		    }
		}
	    }
	}
    }
}
