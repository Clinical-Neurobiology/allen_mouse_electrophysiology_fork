/****************************************************************************
Purpose: output a whl file with values outside interval are -1 -1
Arguments : whl_file interval_file
Input: intervals: 1232131 12312455656
****************************************************************************/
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

  int num_arg_needed=2; // required
  int non_opt_arguments; // given by the user
  string prog_name=argv[0];
  int res_per_whl = 512; // by default
  int opt;
  while ((opt=getopt(argc, argv, "s:")) != -1)
    {
      switch (opt)
	{
	case  's':
	  {
	    res_per_whl=atoi(optarg);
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
	   << " [-s <res_samples_per_whl_sample>] whl_file interval_file\n";
      cerr <<"Here is an example: "<< prog_name << " jc24-1404-0405.whl jc24-1404-0405.intervals" << '\n';
      cerr << '\n';
      cerr <<"option -s, then give the number of res samples per whl sample\n";
      cerr << "you gave:\n";
      for (int i = 0; i < argc; i++)
	{
	  cerr << argv[i] << '\n';
	}
      return (1);
    }

  string whl_file_name = argv[optind];
  string interval_file_name = argv[optind+1];


  ifstream interval_file;
  ifstream whl_file;
  int whl_length = 0;
  int num_intervals = 0;
  string line;
  string* x_y;
  int* interval_start;
  int* interval_end;
  int start;
  int end;
  int num_coord_in_whl = 1;
  

  // get the whl file in arrays
  whl_file.open(whl_file_name.c_str());
  while(getline(whl_file,line) != NULL)
    { whl_length++; }
  whl_file.clear();
  whl_file.seekg(0,ios::beg);
  if (whl_length == 0)
    {
      cerr << "whl_length is 0" << '\n';
      cerr << "File : " << whl_file_name << '\n';
      cerr << "From whl_remove_interval"<< '\n';
      return 1;
    }
  
  // get the data in the array whl_data
  x_y = new string[whl_length];
  for(int i = 0; i < whl_length; i++)
    {
      getline(whl_file,x_y[i]);
    }
  whl_file.close();
  
  // find how many columns there is in the whl
  int length = x_y[0].length();
  for (int i = 0; i < length; i++)
    {
      if (x_y[0].at(i) == ' ')
	{
	  if ( i != length -1)
	    {
	      num_coord_in_whl++;
	    }
	}
    }
  /// get the intervals in memory from file
  interval_file.open(interval_file_name.c_str());
  while(interval_file >> start >> end)
    { num_intervals++;}
  interval_file.clear();
  interval_file.seekg(0,ios::beg);
  if (num_intervals == 0)
    {
      cerr << "num_intervals is 0" << '\n';
      cerr << "File : " << interval_file_name << '\n';
      cerr << "From whl_remove_but_interval"<< '\n';
      return 1;
    }
  
  // get the data in the array interval_start
  interval_start = new int[num_intervals];
  interval_end  = new int[num_intervals];
  
  for (int i = 0; i < num_intervals; i++)
    {
      interval_file >> interval_start[i] >> interval_end[i];
    }
  interval_file.close();
  
  
  // change the res values to whl_index values
  for (int i = 0; i < num_intervals; i++)
    {
      interval_start[i] = interval_start[i]/res_per_whl;
      interval_end[i] = interval_end[i]/res_per_whl;
    }
  
  /// remove the whl values that are not in the intervals
  bool remove;
  for (int i = 0; i < whl_length; i++)
    {
      remove = true;
      for(int j = 0; j < num_intervals; j++)
	{
	  if (i > interval_start[j] && i < interval_end[j])
	    {
	      remove = false;
	    }
	}
      
      if (remove == true)
	{
	  for (int k=0; k < num_coord_in_whl; k++)
	    {
	      if (k==0)
		{
		  x_y[i]="-1";
		}
	      else 
		{
		  x_y[i] = x_y[i] + " -1";
		}
	      
	    }
	}
    }
  ////////////////////print to the std::cout /////////////////////
  for (int i = 0; i < whl_length; i++)
    {
      cout << x_y[i] << '\n';
    }
  //////////////////////free memory /////////////////////////////
  
  delete [] x_y;
  delete [] interval_start;
  delete [] interval_end;
  return 0;
}
