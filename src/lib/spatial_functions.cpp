/*****************************************************************
Functions related to spatial position of the animal
There are functions for 1 or 2-dimension data (map or histograms)
******************************************************************/
#include <string>
#include <iostream>
#include <fstream>
#include <math.h>
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include "libelectro.h"
using namespace std;
bool is_map_empty(int size,
		  double* map)
{
  // a map is empty when it has only -1 and 0 values
  for (int i = 0; i < size; i++)
    {
      if (map[i]!=0 && map[i]!= -1){return false;}
    }
  return true;
}
void map_size(double *x_whl,
	      double *y_whl,
	      int whl_lines,
	      double pixels_per_bin_x,
	      double pixels_per_bin_y,
	      bool with_x_opt,
	      bool with_y_opt,
	      int x_bins_opt,
	      int y_bins_opt,
	      int& num_bins_x,
	      int& num_bins_y,
	      int& total_bins)
{
  // for 2d data
  // get the largest x and y values in whl data
  double max_x = 0;
  double max_y = 0;
  double pixels_x;
  double pixels_y;
  for (int i =0; i < whl_lines; i++)
    {
      if(x_whl[i] > max_x)
	{
	  max_x = x_whl[i];
	}
      if(y_whl[i] > max_y)
	{
	  max_y = y_whl[i];
	}
    }
  pixels_x = max_x+1;
  pixels_y = max_y+1;
  
  // depending on whether the user gaves values via program's -x and -y options
  if (with_x_opt==true)
    {
      num_bins_x = x_bins_opt;
    }
  else
    {
      num_bins_x=(int)(pixels_x/pixels_per_bin_x) + 1; // +1 is in case of residual
    }
  if (with_y_opt==true)
    {
      num_bins_y = y_bins_opt;
    }
  else
    {  
      num_bins_y =(int)(pixels_y/pixels_per_bin_y) + 1; // if someone change the setup
    }
  // total size of the map
  total_bins = num_bins_x*num_bins_y;
}
void map_size_power_2(double *x_whl,
		      double *y_whl,
		      int whl_lines,
		      double pixels_per_bin_x,
		      double pixels_per_bin_y,
		      int& num_bins_x,
		      int& num_bins_y,
		      int& total_bins)
{
  // for 2d maps
  double max_x = 0;
  double max_y = 0;
  double pixels_x;
  double pixels_y;
  for (int i =0; i < whl_lines; i++)
    {
      if(x_whl[i] > max_x)
	{
	  max_x = x_whl[i];
	}
      if(y_whl[i] > max_y)
	{
	  max_y = y_whl[i];
	}
    }
  pixels_x = max_x+1;
  pixels_y = max_y+1;
  num_bins_x=(int)(pixels_x/pixels_per_bin_x) + 1; // +1 is in case of residual
  num_bins_y =(int)(pixels_y/pixels_per_bin_y) + 1; // if someone change the setup
  // find the smallest power of 2 that would be bigger than the min map
  int i=1;
  while ((int)pow((double)2,(double)i)<num_bins_x)
    {
      i++;
    }
  num_bins_x=(int)pow((double)2,(double)i);
  i=1;
  while ((int)pow((double)2,(double)i)<num_bins_y)
    {
      i++;
    }
  num_bins_y=(int)pow((double)2,(double)i);
  total_bins = num_bins_x*num_bins_y;
}

void map_size_autocorrelation(double *x_whl,
			      double *y_whl,
			      int whl_lines,
			      double pixels_per_bin_x,
			      double pixels_per_bin_y,
			      int& num_bins_x,
			      int& num_bins_y,
			      int& total_bins)
{
  /* for 2d data
      the array will have twice the size of the normal array for a 2d map
      the idea is that 0,0 is in the middel of the array
      at num_bins_x/2, num_bins_y/2

  */
  double max_x = 0;
  double max_y = 0;
  double pixels_x;
  double pixels_y;
  for (int i =0; i < whl_lines; i++)
    {
      if(x_whl[i] > max_x)
	{
	  max_x = x_whl[i];
	}
      if(y_whl[i] > max_y)
	{
	  max_y = y_whl[i];
	}
    }
  pixels_x = max_x+1;
  pixels_y = max_y+1;
  num_bins_x=((int)(pixels_x/pixels_per_bin_x + 1))*2;   // +1 is in case of residual, *2 because it is for spatial autocorrelation and not map
  num_bins_y=((int)(pixels_y/pixels_per_bin_y + 1))*2; // if someone change the setup
  // total size of the map
  total_bins = num_bins_x*num_bins_y;
  
  if(total_bins==0)
    {
      cerr << "In map_size_autocorrelation, total_bins is set to 0\n";
    }
}




void map_size(double *x_whl,
	      int whl_lines,
	      double pixels_per_bin_x,
	      bool with_x_opt,
	      int x_bins_opt,
	      int& num_bins_x,
	      int& total_bins)
{
  // for 1d data
  // get the largest x values in whl data
  double max_x = 0;
  double pixels_x;
  for (int i =0; i < whl_lines; i++)
    {
      if(x_whl[i] > max_x)
	{
	  max_x = x_whl[i];
	}
    }
  pixels_x = max_x+1;
  
  // depending on whether the user gaves values via program's -x  option
  if (with_x_opt==true)
    {
      num_bins_x = x_bins_opt;
    }
  else
    {
      num_bins_x=(int)(pixels_x/pixels_per_bin_x) + 1; // +1 is in case of residual
    }
  // total size of the map
  total_bins = num_bins_x;
}


int get_num_spikes_one_cell(string prog_name,
			    int target_cell,
			    int start_index,
			    int end_index,
			    int* res,
			    int* clu,
			    int  res_lines)
{
  if (start_index>=res_lines || end_index>=res_lines)
    {
      cerr << "get_num_spikes_one_cell called from " << prog_name
	   << "start_interval or end_interval is >= to res_lines\n"
	   << "res_lines: " << res_lines
	   << " start_index: "<< start_index
	   << " end_index: " << end_index << '\n';
      return -1;
    }
  
  // get the sum of spikes within the intervals
  int sum = 0;
  for (int j = start_index; j <= end_index;j++)
    {
      if(clu[j]==target_cell){sum++;}
    } 
  return sum;
}
int get_num_spikes_one_cell_phase_band(string prog_name,
				       int target_cell,
				       int start_index,
				       int end_index,
				       int* res,
				       int* clu,
				       int  res_lines,
				       double min_phase,
				       double max_phase,
				       double* phase_spike)
{
  if (start_index>=res_lines || end_index>=res_lines)
    {
      cerr << "get_num_spikes_one_cell_phase_band called from " << prog_name
	   << "start_interval or end_interval is >= to res_lines\n"
	   << "res_lines: " << res_lines
	   << " start_index: "<< start_index
	   << " end_index: " << end_index << '\n';
      return -1;
    }
  // get the sum of spikes from a cell at a given phase within the intervals
  int sum = 0;
  for (int j = start_index; j <= end_index;j++)
    {
      if(clu[j]==target_cell&&phase_spike[j]>=min_phase&&phase_spike[j]<max_phase){sum++;}
    } 
  return sum;
}

void get_x_and_y_bin_from_index(int x_bins,
				int y_bins,
				int index,
				int& x_bin,
				int& y_bin)
{
  //index=((bin_x * y_bins) + bin_y)
  x_bin=index/y_bins;
  y_bin=index%y_bins;
}
int get_index_from_x_and_y_bin(int x_bins,
			       int y_bins,
			       int x_bin,
			       int y_bin)
{
  return ((x_bin * y_bins) + y_bin);
}




void get_x_and_y_position_from_index(int x_bins, // num of bins x
				     int y_bins, // num of bins y
				     double x_pixels_per_bin,
				     double y_pixels_per_bin,
				     int index,
				     double& x_position,
				     double& y_position)
{
  int x_bin, y_bin;
  x_bin=index/y_bins;
  y_bin=index%y_bins;
  x_position=(x_bin*x_pixels_per_bin)+(x_pixels_per_bin/2);
  y_position=(y_bin*y_pixels_per_bin)+(y_pixels_per_bin/2);
}
void get_x_and_y_position_from_res(string prog_name,
				   int num_bins_x,
				   int num_bins_y,
				   int res,
				   double *x_whl,
				   double *y_whl,
				   int whl_lines,
				   int res_samples_per_whl_sample,
				   double& x_position,
				   double& y_position)
{
  int whl_index;
  int residual;
  whl_index = (res / res_samples_per_whl_sample) - 1;
  if (whl_index >=  whl_lines || (whl_index < 0 && whl_index != -1))
    {
      cerr << prog_name << ": whl file is too small for some res value\n" << '\n';
      cerr << "whl_line: " << whl_lines << "   spk time/res_samples_per_whl_sample: " 
	   << res/res_samples_per_whl_sample << '\n';
      cerr << "error from spike_position function" << '\n';
    }
  residual = res % res_samples_per_whl_sample;
  // spikes before the first frame capture
  if (whl_index == -1)
    {
      x_position = x_whl[0];
      y_position = y_whl[0];
    }
  
  // spikes between the first and last frame capture
  if ((whl_index < whl_lines -1) && (whl_index != -1))
    {
      x_position =
	x_whl[whl_index] +
	((x_whl[whl_index+1]- x_whl[whl_index])
	 /res_samples_per_whl_sample * residual);
      
      y_position =
	y_whl[whl_index] +
	((y_whl[whl_index+1]- y_whl[whl_index])
	 /res_samples_per_whl_sample * residual);
    }
  
  // if spikes after the last frame capture
  if (whl_index == whl_lines -1)
    {
      x_position = x_whl[whl_index];
      y_position = y_whl[whl_index];
    }
  // cope with the -1 in whl
  if (x_whl[whl_index] == -1.0 || x_whl[whl_index+1]==-1.0)
    {
      x_position = -1.0;
      y_position = -1.0;
    }
}

void mean_speed_map(string prog_name,
		    int num_bins_x,
		    int num_bins_y, 
		    double pixels_per_bin_x,
		    double pixels_per_bin_y,
		    int  total_bins,
		    double* x_whl,
		    double* y_whl,
		    int whl_lines,
		    int* start_interval,
		    int* end_interval,
		    int interval_lines,
		    double* speed_map,
		    double ms_per_sample,
		    int res_samples_per_whl_sample,
		    int res_sampling_rate,
		    double smoothing_factor,
		    double pixels_per_cm)
{
  double* speed; 
  double* time_map; // to get the mean
  double* occ_map;
  int look_back_max=4;
  int look_ahead_max = 4;
  double smoothing_factor_speed=2;

  int min_occ = 20; // minimum time spent in a bin
  double max_speed=60; // past this it is probably not valid speed for a mouse
  // variable to deal with the intervals
  int res_value_for_whl_sample; // time in res associated with a whl sample
  int start_res_value; // starting time of a whl sample in res value
  int end_res_value; // end time of a whl sample
  int res_value_to_add; // number of res inside the interval
  int interval_index=0;
  double time_to_add;
  int bin_x; // where to add the time in the map
  int bin_y;

  speed = new  double [whl_lines];
  time_map = new double[total_bins];
  occ_map= new double[total_bins];
  speed_from_whl(x_whl, y_whl, speed, whl_lines, look_back_max, look_ahead_max, pixels_per_cm, res_sampling_rate, res_samples_per_whl_sample);

  for(int i = 0; i < whl_lines; i++)
    {
      if(speed[i] != -1.0 && speed[i]>max_speed)
	{
	  speed[i]=-1.0;
	}
    }
  smooth_double_gaussian(prog_name,speed,whl_lines, smoothing_factor_speed,-1.0);
  

  // set the map to 0
  for(int i = 0; i < total_bins; i++)
    {
      speed_map[i] = 0;
      time_map[i] = 0;
      occ_map[i]=0;
    }

  // loop with the speed data
  for(int i = 0; i < whl_lines; i++)
    {
      if (x_whl[i] != -1.0)
	{
	  // get the begining of the period cover by this whl sample, in res value
	  res_value_for_whl_sample=(res_samples_per_whl_sample*i)+res_samples_per_whl_sample;
	  start_res_value=res_value_for_whl_sample-(res_samples_per_whl_sample/2); // start of whl sample
	  end_res_value=res_value_for_whl_sample+(res_samples_per_whl_sample/2); // end of whl sample
	  // start with the assumption that time to add is  = 0; as if outside the valid intervals
	  res_value_to_add=0;
	  
	  // then add res_time if there are intervals between start_res_value and end_res_value
	  while(start_interval[interval_index]<end_res_value && interval_index<interval_lines)
	    {
	      if(end_interval[interval_index]>start_res_value) // need to add some time
		{
		  // add the total interval time, and then remove what is not overlapping the whl sample
		  res_value_to_add=end_interval[interval_index]-start_interval[interval_index]; 
		  
		  if (start_interval[interval_index]<start_res_value)
		    {
		      res_value_to_add=res_value_to_add-(start_res_value-start_interval[interval_index]);
		    }
		  if (end_interval[interval_index]>end_res_value)
		    {
		      res_value_to_add=res_value_to_add-(end_interval[interval_index]-end_res_value);
		    }
		}
	      interval_index++; // go to the next interval
	    }
	  interval_index--;
	  // calculate the time in ms, and add it to the right bin of the occ map
	  time_to_add=ms_per_sample*((double)res_value_to_add/res_samples_per_whl_sample);
	  bin_x = (int) x_whl[i]/pixels_per_bin_x;
	  bin_y = (int) y_whl[i]/pixels_per_bin_y;

	  // check if it falls in the map
	  if ((bin_x<num_bins_x)&&(bin_y<num_bins_y))
	    {
	      assert(((bin_x * num_bins_y) + bin_y) < (num_bins_x * num_bins_y));
	      occ_map[(bin_x * num_bins_y) + bin_y]=occ_map[(bin_x * num_bins_y) + bin_y] +time_to_add;
	      if(speed[i]!=-1.0)
		{
		  speed_map[(bin_x * num_bins_y) + bin_y]=speed_map[(bin_x * num_bins_y) + bin_y] + (speed[i]*time_to_add);
		  time_map[(bin_x * num_bins_y) + bin_y]=time_map[(bin_x * num_bins_y) + bin_y] + time_to_add;
		}
	    }
	}
    }
  

  // set the bins that have less then min_occ ms
  for(int x = 0; x < num_bins_x; x++)
    {
      for(int y = 0; y < num_bins_y; y++)
	{
	  if (occ_map[(x*num_bins_y) + y] <= min_occ)
	    {
	      occ_map[(x*num_bins_y) + y] = -1.0;
	    }
	}
    }

  // remove the bins that are isolated in space
  int moving_x;
  int moving_y;
  int factor=1;
  int smoothing_line = (factor*2)+1;
  int moving_index;
  int adjacent_pos;
  int index;
  for(int x = 0; x < num_bins_x; x++)
    {
      for(int y = 0; y < num_bins_y; y++)
	{
	  index = (x*num_bins_y) + y;
	  if (occ_map[index] != -1.0)
	    {
	      adjacent_pos=0;
 	      // move to top left and then add valid bin to data
	      moving_x = x - factor;
	      for(int xx = 0; xx < smoothing_line; xx++)
		{
		  moving_y = y - factor;
		  for(int yy = 0; yy < smoothing_line; yy++)
		    {
		      if((moving_x >= 0) && 
			 (moving_x < num_bins_x) &&
			 (moving_y >= 0) &&
			 (moving_y < num_bins_y))
			{
 			  moving_index = (moving_x * num_bins_y) + moving_y;
			  assert((moving_index < num_bins_y*num_bins_x) &&
				 (moving_index >= 0));
			  
			  if ( occ_map[moving_index] > 0)
			    {adjacent_pos++;}
			}
		      moving_y++;
		    }
		  moving_x++;
		}
	      if (adjacent_pos < 2)
		{
		  occ_map[index] = -1.0;
		}
	    }
	}
    }

  // get the mean speed and -1 to values that occ_map is at -1

  for(int i = 0; i < total_bins; i++)
    {
      if(speed_map[i]!=-1.0 && occ_map[i]!=-1.0)
	{
	  if(time_map[i]!=0)
	    {
	      speed_map[i]=speed_map[i]/time_map[i];
	    }
	  else
	    {
	      speed_map[i]=-1;
	    }
	}
      else
	{
	  speed_map[i]=-1.0;
	}
    }


  // smooth the speed map
  smooth_double_gaussian(prog_name,speed_map,num_bins_x, num_bins_y, smoothing_factor,-1.0);  
  delete[] occ_map;
  delete[] speed;
  delete[] time_map;
}


void occupancy_map(int x_bins, // num of bins x
		   int y_bins, // num of bins y
		   double pixels_per_bin_x,
		   double pixels_per_bin_y,
		   double *x_whl, 
		   double *y_whl,
		   int whl_lines, // num lines in whl data
		   double *map, // occupancy map
		   double ms_per_sample, // ms per sample for whl data
		   int *start_interval, // starts of the intervals in res value
		   int *end_interval, // ends of intervals in res value
		   int interval_lines, // number of intervals
		   int res_samples_per_whl_sample)
{
  /**********************************************************************
     Create the occupancy map for 2d firing map
     This add  ms_per_sample for every valid whl value that is in 
     the intervals given valid whl values outside the intervals 
     will not be added to occupancy map.
     If a valid whl value is for a period outside intervals,
     the right proportion of time will be removed
    
     There is a minimum time that the animal has to 
     spend in a bin for it to be valid; see variable min_occ

     Bins that are on there own in space are removed.
  ************************************************************************/
  int min_occ = 20; // minimum time spent in a bin
    // variable to deal with the intervals
  int res_value_for_whl_sample; // time in res associated with a whl sample
  int start_res_value; // starting time of a whl sample in res value
  int end_res_value; // end time of a whl sample
  int res_value_to_add; // number of res inside the interval
  int interval_index=0;
  double time_to_add;
  int bin_x; // where to add the time in the map
  int bin_y;
  // set the map to 0
  for(int x = 0; x < x_bins; x++)
    {
      for(int y = 0; y < y_bins; y++)
	{
	  map[(x*y_bins) + y] = 0;
	}
    }
  // loop with the whl data
  for(int i = 0; i < whl_lines; i++)
    {
      if (x_whl[i] != -1.0)
	{
	  // get the begining of the period cover by this whl sample, in res value
	  res_value_for_whl_sample=(res_samples_per_whl_sample*i)+res_samples_per_whl_sample;
	  start_res_value=res_value_for_whl_sample-(res_samples_per_whl_sample/2); // start of whl sample
	  end_res_value=res_value_for_whl_sample+(res_samples_per_whl_sample/2); // end of whl sample
	  // start with the assumption that time to add is  = 0; as if outside the valid intervals
	  res_value_to_add=0;
	  
	  // then add res_time if there are intervals between start_res_value and end_res_value
	  while(start_interval[interval_index]<end_res_value && interval_index<interval_lines)
	    {
	      if(end_interval[interval_index]>start_res_value) // need to add some time
		{
		  // add the total interval time, and then remove what is not overlapping the whl sample
		  res_value_to_add=end_interval[interval_index]-start_interval[interval_index]; 
		  
		  if (start_interval[interval_index]<start_res_value)
		    {
		      res_value_to_add=res_value_to_add-(start_res_value-start_interval[interval_index]);
		    }
		  if (end_interval[interval_index]>end_res_value)
		    {
		      res_value_to_add=res_value_to_add-(end_interval[interval_index]-end_res_value);
		    }
		}
	      interval_index++; // go to the next interval
	    }
	  interval_index--;
	  // calculate the time in ms, and add it to the right bin of the occ map
	  time_to_add=ms_per_sample*((double)res_value_to_add/res_samples_per_whl_sample);
	  bin_x = (int) x_whl[i]/pixels_per_bin_x;
	  bin_y = (int) y_whl[i]/pixels_per_bin_y;

	  // check if it falls in the map
	  if ((bin_x<x_bins)&&(bin_y<y_bins))
	    {
	      assert(((bin_x * y_bins) + bin_y) < (x_bins * y_bins));
	      map[(bin_x * y_bins) + bin_y]=
		map[(bin_x * y_bins) + bin_y] +
		time_to_add;
	    }
	}
    }
  
  // set the bins that have less then min_occ ms
  for(int x = 0; x < x_bins; x++)
    {
      for(int y = 0; y < y_bins; y++)
	{
	  if (map[(x*y_bins) + y] <= min_occ)
	    {
	      map[(x*y_bins) + y] = -1.0;
	    }
	}
    }
  // remove the bins that are isolated in space
  int moving_x;
  int moving_y;
  int factor=1;
  int smoothing_line = (factor*2)+1;
  int moving_index;
  int adjacent_pos;
  int index;
  for(int x = 0; x < x_bins; x++)
    {
      for(int y = 0; y < y_bins; y++)
	{
	  index = (x*y_bins) + y;
	  if (map[index] != -1.0)
	    {
	      adjacent_pos=0;
 	      // move to top left and then add valid bin to data
	      moving_x = x - factor;
	      for(int xx = 0; xx < smoothing_line; xx++)
		{
		  moving_y = y - factor;
		  for(int yy = 0; yy < smoothing_line; yy++)
		    {
		      if((moving_x >= 0) && 
			 (moving_x < x_bins) &&
			 (moving_y >= 0) &&
			 (moving_y < y_bins))
			{
 			  moving_index = (moving_x * y_bins) + moving_y;
			  assert((moving_index < y_bins*x_bins) &&
				 (moving_index >= 0));
			  
			  if ( map[moving_index] > 0)
			    {adjacent_pos++;}
			}
		      moving_y++;
		    }
		  moving_x++;
		}
	      if (adjacent_pos < 2)
		{
		  map[index] = -1.0;
		}
	    }
	}
    }
}

void spike_triggered_occupancy_hd_histo(int num_bins, 
					double degrees_per_bin, 
					double *hd_whl,
					int whl_lines, 
					double *histo,
					double ms_per_sample,
					int *start_interval, 
					int *end_interval, 
					int interval_lines, 
					int res_samples_per_whl_sample,
					int* res, int* clu, int res_lines, 
					int target_cell,
					double min_isi_ms, double max_isi_ms,
					int res_sampling_rate,
					double* hd_spike)
{

  /*****************************************************************************
     Create the occupancy histogram for spike triggered hd maps

     This add ms_per_sample for every valid hd_whd value that is in 
     the intervals given valid whl values 

     outside the intervals will not be added to occupancy map.

     If a valid whl value is for a period outside intervals,
     the right proportion of time will be removed
    
     There is a minimum time that the animal has to 
     spend in a bin for it to be valid; see variable min_occ
 
  ********************************************************************************/
  int min_occ = 1000; // minimum time spent in a bin
    // variable to deal with the intervals
  int res_value_for_whl_sample; // time in res associated with a whl sample
  int start_res_value; // starting time of a whl sample in res value
  int end_res_value; // end time of a whl sample
  int res_value_to_add; // number of res inside the interval
  int interval_index=0;
  double time_to_add;
  int bin; // where to add the time in the map
  int res_start_window; // start of window around the spike
  int res_end_window; // end of window around the spike
  int whl_index_start_window; // index in whl array of the start of window around the spike
  int whl_index_end_window; // index in whl array of the end of window around the spike
  double relative_hd_whl;
  int min_isi_res=(int)(min_isi_ms*res_sampling_rate/1000);
  int max_isi_res=(int)(max_isi_ms*res_sampling_rate/1000);
  int total_spikes=0;

  // set the map to 0
  for(int x = 0; x < num_bins; x++)
    histo[x] = 0;
  
  // loop for each valid spike of the target cell (hd_spike != -1)
  for (int i = 0; i < res_lines; i++)
    {
      if(clu[i]==target_cell&&res[i]!=-1&&hd_spike[i]!=-1)
	{
	  total_spikes++;
	  // find the beginning and end of res values that we may add around the spike
	  res_start_window=res[i]+min_isi_res;
	  res_end_window=res[i]+max_isi_res;
	  if(res_start_window<0) res_start_window=0; // make sure this is not set to negative value
	  
	  // get index of whl for the start and end of window
	  whl_index_start_window=(res_start_window/res_samples_per_whl_sample)-1;
	  whl_index_end_window=(res_end_window/res_samples_per_whl_sample)-1;
	  if (whl_index_start_window>= whl_lines) whl_index_start_window=whl_lines-1;
	  if (whl_index_start_window<0) whl_index_start_window=0;
	  if (whl_index_end_window>=whl_lines) whl_index_end_window=whl_lines-1;
	  if (whl_index_end_window<0) whl_index_end_window=0;


	  // cerr << res[i] << " " 
	  //      << res_start_window << " "
	  //      << res_end_window << " "
	  //      << whl_index_start_window << " " 
	  //      << whl_index_end_window << '\n';
	  // add the time of the window around this spike
	  for(int j = whl_index_start_window; j < whl_index_end_window; j++)
	    {
	      if (hd_whl[j] != -1.0)
		{
		  // get the begining of the period cover by this whl sample, in res value
		  res_value_for_whl_sample=(res_samples_per_whl_sample*j)+res_samples_per_whl_sample;
		  start_res_value=res_value_for_whl_sample-(res_samples_per_whl_sample/2); // start of whl sample
		  end_res_value=res_value_for_whl_sample+(res_samples_per_whl_sample/2); // end of whl sample

		  // start with the assumption that time to add is  = 0; as if outside the valid intervals
		  res_value_to_add=0;
		  
		  // then add res_time if there are intervals around start_res_value and end_res_value
		  while(start_interval[interval_index]<end_res_value && interval_index<interval_lines)
		    {
		      if(end_interval[interval_index]>start_res_value) // need to add some time
			{
			  // add the total interval time, and then remove what is not overlapping the whl sample
			  res_value_to_add=end_interval[interval_index]-start_interval[interval_index]; 
			  
			  if (start_interval[interval_index]<start_res_value)
			    {
			      res_value_to_add=res_value_to_add-(start_res_value-start_interval[interval_index]);
			    }
			  if (end_interval[interval_index]>end_res_value)
			    {
			      res_value_to_add=res_value_to_add-(end_interval[interval_index]-end_res_value);
			    }
			}
		      interval_index++; // go to the next interval
		    }
		  interval_index--;
		  
		  if(res_value_to_add>0)
		    {
		      // calculate the time in ms, and add it to the right bin of the occ map
		      time_to_add=ms_per_sample*((double)res_value_to_add/res_samples_per_whl_sample);

		      

		      // get the relative hd of whl for this sample
		      relative_hd_whl=hd_whl[j]-hd_spike[i]; // varies between -360 and 360
		      // adjust so that it varies from -180 to 179.99
		      if(relative_hd_whl < -180) 
			{
			  relative_hd_whl=relative_hd_whl+360;
			}
		      if(relative_hd_whl>=180)
			{
			  relative_hd_whl=relative_hd_whl-360;
			}

		      bin = (int)((num_bins/2)+(relative_hd_whl/degrees_per_bin));
		      // check if it falls in the map
		      if (bin<num_bins)
			{
			  histo[bin]= histo[bin] + time_to_add;
			}
		    }
		}
	    }
	}
    }
  
  // set the bins that have less then min_occ ms
  for(int x = 0; x < num_bins; x++)
    if (histo[x] <= min_occ)
      histo[x] = -1.0;
}

void spike_triggered_occupancy_map(int x_bins, // num of bins x
				   int y_bins, // num of bins y
				   double pixels_per_bin_x,
				   double pixels_per_bin_y,
				   double *x_whl, 
				   double *y_whl,
				   int whl_lines, // num lines in whl data
				   double *map, // occupancy map
				   double ms_per_sample, // ms per sample for whl data
				   int *start_interval, // starts of the intervals in res value
				   int *end_interval, // ends of intervals in res value
				   int interval_lines, // number of intervals
				   int res_samples_per_whl_sample,
				   int* res,
				   int* clu,
				   int res_lines,
				   int target_cell,
				   double min_isi_ms,
				   double max_isi_ms,
				   int res_sampling_rate,
				   double* x_spike,
				   double* y_spike)
{
  /*****************************************************************************
     Create the occupancy map for 2d firing map with spike triggered method

     This add  ms_per_sample for every valid whl value that is in 
     the intervals given valid whl values outside the intervals 
     will not be added to occupancy map.
     If a valid whl value is for a period outside intervals,
     the right proportion of time will be removed
    
     There is a minimum time that the animal has to 
     spend in a bin for it to be valid; see variable min_occ

     Bins that are on there own in space are removed.
  ********************************************************************************/
  int min_occ = 500; // minimum time spent in a bin
    // variable to deal with the intervals
  int res_value_for_whl_sample; // time in res associated with a whl sample
  int start_res_value; // starting time of a whl sample in res value
  int end_res_value; // end time of a whl sample
  int res_value_to_add; // number of res inside the interval
  int interval_index=0;
  double time_to_add;
  int bin_x; // where to add the time in the map
  int bin_y;
  int res_start_window; // start of window around the spike
  int res_end_window; // end of window around the spike
  int whl_index_start_window; // index in whl array of the start of window around the spike
  int whl_index_end_window; // index in whl array of the end of window around the spike
  double relative_x_whl;
  double relative_y_whl;
  int min_isi_res=(int)(min_isi_ms*res_sampling_rate/1000);
  int max_isi_res=(int)(max_isi_ms*res_sampling_rate/1000);
  

  // set the map to 0
  for(int x = 0; x < x_bins; x++)
    {
      for(int y = 0; y < y_bins; y++)
	{
	  map[(x*y_bins) + y] = 0;
	}
    }

  // loop for each valid spike of the target cell (x_spike and y_spike != -1)
  for (int i = 0; i < res_lines; i++)
    {
      if(clu[i]==target_cell&&res[i]!=-1&&x_spike[i]!=-1&&y_spike[i]!=-1)
	{
	  // find start and end of window
	  res_start_window=res[i]+min_isi_res;
	  res_end_window=res[i]+max_isi_res;

	  if(res_start_window<0) res_start_window=0; // make sure this is not set to negative value
	  
	  // get index of whl for the start and end of window
	  whl_index_start_window=(res_start_window/res_samples_per_whl_sample)-1;
	  whl_index_end_window=(res_end_window/res_samples_per_whl_sample)-1;
	  if (whl_index_start_window>= whl_lines) whl_index_start_window=whl_lines-1;
	  if (whl_index_start_window<0) whl_index_start_window=0;
	  if (whl_index_end_window>=whl_lines) whl_index_end_window=whl_lines-1;
	  if (whl_index_end_window<0) whl_index_end_window=0;

	  // add the time of the window around this spike
	  for(int j = whl_index_start_window; j < whl_index_end_window; j++)
	    {
	      if (x_whl[j] != -1.0)
		{
		  // get the begining of the period cover by this whl sample, in res value
		  res_value_for_whl_sample=(res_samples_per_whl_sample*j)+res_samples_per_whl_sample;
		  start_res_value=res_value_for_whl_sample-(res_samples_per_whl_sample/2); // start of whl sample
		  end_res_value=res_value_for_whl_sample+(res_samples_per_whl_sample/2); // end of whl sample

		  // start with the assumption that time to add is  = 0; as if outside the valid intervals
		  res_value_to_add=0;
		  
		  // then add res_time if there are intervals around start_res_value and end_res_value
		  while(start_interval[interval_index]<end_res_value && interval_index<interval_lines)
		    {
		      if(end_interval[interval_index]>start_res_value) // need to add some time
			{
			  // add the total interval time, and then remove what is not overlapping the whl sample
			  res_value_to_add=end_interval[interval_index]-start_interval[interval_index]; 
			  
			  if (start_interval[interval_index]<start_res_value)
			    {
			      res_value_to_add=res_value_to_add-(start_res_value-start_interval[interval_index]);
			    }
			  if (end_interval[interval_index]>end_res_value)
			    {
			      res_value_to_add=res_value_to_add-(end_interval[interval_index]-end_res_value);
			    }
			}
		      interval_index++; // go to the next interval
		    }
		  interval_index--;
		  
		  if(res_value_to_add>0)
		    {
		      // calculate the time in ms, and add it to the right bin of the occ map
		      time_to_add=ms_per_sample*((double)res_value_to_add/res_samples_per_whl_sample);

		      // get the relative position of whl for this sample
		      relative_x_whl=x_whl[j]-x_spike[i];
		      relative_y_whl=y_whl[j]-y_spike[i];


		      bin_x = (int)((x_bins/2)+(relative_x_whl/pixels_per_bin_x));
		      bin_y = (int)((y_bins/2)+(relative_y_whl/pixels_per_bin_y));

		      // check if it falls in the map
		      if ((bin_x<x_bins)&&(bin_y<y_bins))
			{
			  assert(((bin_x * y_bins) + bin_y) < (x_bins * y_bins));
			  map[(bin_x * y_bins) + bin_y]=
			    map[(bin_x * y_bins) + bin_y] +
			    time_to_add;
			}
		    }
		}
	    }
	}
    }
  
  // set the bins that have less then min_occ ms
  for(int x = 0; x < x_bins; x++)
    {
      for(int y = 0; y < y_bins; y++)
	{
	  if (map[(x*y_bins) + y] <= min_occ)
	    {
	      map[(x*y_bins) + y] = -1.0;
	    }
	}
    }

  // remove the bins that are isolated in space
  int moving_x;
  int moving_y;
  int factor=1;
  int smoothing_line = (factor*2)+1;
  int moving_index;
  int adjacent_pos;
  int index;
  for(int x = 0; x < x_bins; x++)
    {
      for(int y = 0; y < y_bins; y++)
  	{
  	  index = (x*y_bins) + y;
  	  if (map[index] != -1.0)
  	    {
  	      adjacent_pos=0;
  	      // move to top left and then add valid bin to data
  	      moving_x = x - factor;
  	      for(int xx = 0; xx < smoothing_line; xx++)
  		{
  		  moving_y = y - factor;
  		  for(int yy = 0; yy < smoothing_line; yy++)
  		    {
  		      if((moving_x >= 0) && 
  			 (moving_x < x_bins) &&
  			 (moving_y >= 0) &&
  			 (moving_y < y_bins))
  			{
  			  moving_index = (moving_x * y_bins) + moving_y;
  			  assert((moving_index < y_bins*x_bins) &&
  				 (moving_index >= 0));
			  
  			  if ( map[moving_index] > 0)
  			    {adjacent_pos++;}
  			}
  		      moving_y++;
  		    }
  		  moving_x++;
  		}
  	      if (adjacent_pos < 2)
  		{
  		  map[index] = -1.0;
  		}
  	    }
  	}
    }
}



void print_spike_triggered_path_per_cell(string prog_name,int* cells,int num_cells,double* x_whl,double* y_whl, int whl_lines,int* res, int* clu, int res_lines, double* x_spike, double* y_spike, int* start_interval, int* end_interval, int interval_lines, double ms_per_sample, int res_samples_per_whl_sample, int time_ms_around_spike,int res_sampling_rate)
{
  /*****************************************************************************
     Print the paths used in the spike triggered occupancy maps
  ********************************************************************************/

  int res_start_window; // start of window around the spike
  int res_end_window; // end of window around the spike
  int whl_index_start_window; // index in whl array of the start of window around the spike
  int whl_index_end_window; // index in whl array of the end of window around the spike
    int path_count=0;
  int target_cell;
  for (int k = 0; k < num_cells;k++)
    {
      target_cell=cells[k];
      path_count=0;
      // loop for each valid spike of the target cell (x_spike and y_spike != -1)
      for (int i = 0; i < res_lines; i++)
	{
	  if(clu[i]==target_cell&&res[i]!=-1&&x_spike[i]!=-1&&y_spike[i]!=-1)
	    {
	      // find the beginning and end of res values that we may add around the spike
	      res_start_window=res[i]-(time_ms_around_spike*res_sampling_rate/1000);
	      res_end_window=res[i]+(time_ms_around_spike*res_sampling_rate/1000);
	      if(res_start_window<0) res_start_window=0; // make sure this is not set to negative value
	      
	      // get index of whl for the start and end of window
	      whl_index_start_window=(res_start_window/res_samples_per_whl_sample)-1;
	      whl_index_end_window=(res_end_window/res_samples_per_whl_sample)-1;
	      if (whl_index_start_window>= whl_lines) whl_index_start_window=whl_lines-1;
	      if (whl_index_start_window<0) whl_index_start_window=0;
	      if (whl_index_end_window>=whl_lines) whl_index_end_window=whl_lines-1;
	      if (whl_index_end_window<0) whl_index_end_window=0;
	      
	      // add the time of the window around this spike
	      for(int j = whl_index_start_window; j < whl_index_end_window; j++)
		{
		  if (x_whl[j] != -1.0)
		    {
		
		      cout << target_cell << " " << path_count << " " << x_whl[j]-x_spike[i] << " " << y_whl[j]-y_spike[i] << '\n';
		    }
		}
	      path_count++;
	    }
	}
    }
}


void print_spike_triggered_spikes_per_cell(string prog_name,int* cells,int num_cells,double* x_whl,double* y_whl, int whl_lines,int* res, int* clu, int res_lines, double* x_spike, double* y_spike, int* start_interval, int* end_interval, int interval_lines, double ms_per_sample, int res_samples_per_whl_sample, int time_ms_around_spike,int res_sampling_rate)
{
  /***************************************************************************************
     Print the relative position of the spikes  used in the spike triggered occupancy maps
  ****************************************************************************************/
  int res_start_window; // start of window around the spike
  int res_end_window; // end of window around the spike
  int path_count=0;
  int target_cell;
  int j;
  for (int k = 0; k < num_cells;k++)
    {
      target_cell=cells[k];
      path_count=0;
      // loop for each valid spike of the target cell (x_spike and y_spike != -1)
      for (int i = 0; i < res_lines; i++)
	{
	  if(clu[i]==target_cell&&res[i]!=-1&&x_spike[i]!=-1&&y_spike[i]!=-1)
	    {
	      // find the beginning and end of res values that we may add around the spike
	      res_start_window=res[i]-(time_ms_around_spike*res_sampling_rate/1000);
	      res_end_window=res[i]+(time_ms_around_spike*res_sampling_rate/1000);
	      
	      // check for spikes that occurred before
	      j=i-1;
	      while(res[j]>res_start_window&&j>=0)
		{
		  // if spike of the same cell and res and position are valid
		  if(clu[j]==target_cell&&res[j]!=-1.0&&x_spike[j]!=-1.0&&y_spike[j]!=-1.0)
		    {
		      cout << target_cell << " " << path_count << " " << x_spike[j]-x_spike[i] << " " << y_spike[j]-y_spike[i] << '\n';
		    }
		  j--;
		}
	      
	      // check for spikes that occurred after
	      j=i+1;
	      while(res[j]<res_end_window&&j<res_lines)
		{
		  // if spike of the same cell and res and position are valid
		  if(clu[j]==target_cell&&res[j]!=-1.0&&x_spike[j]!=-1.0&&y_spike[j]!=-1.0)
		    {
		      cout << target_cell << " " << path_count << " " << x_spike[j]-x_spike[i] << " " << y_spike[j]-y_spike[i] << '\n';
		    }
		  j++;
		}
	      path_count++;
	    }
	}
    }
}




void update_occupancy_map(int x_bins, // num of bins x
			  int y_bins, // num of bins y
			  double pixels_per_bin_x,
			  double pixels_per_bin_y,
			  double *x_whl, 
			  double *y_whl,
			  int whl_lines, // num lines in whl data
			  double *map, // occupancy map
			  double ms_per_sample, // ms per sample for whl data
			  int start_interval, // starts of the intervals in res value
			  int end_interval, // ends of intervals in res value
			  int res_samples_per_whl_sample)
{
  /**********************************************************************
     Update an occupancy map using only the data from an interval
     
     This adds  ms_per_sample for every valid whl value that is in 
     the intervals.

     If a valid whl value is for a period outside intervals,
     the right proportion of time will be removed
         
  ************************************************************************/
    
  // variable to deal with the intervals
  int res_value_for_whl_sample; // time in res associated with a whl sample
  int start_res_value; // starting time of a whl sample in res value
  int end_res_value; // end time of a whl sample
  int res_value_to_add; // number of res inside the interval
  double time_to_add;
  int bin_x; // where to add the time in the map
  int bin_y;
  int index_first;
  int index_last;
  
  index_first=(int)((start_interval-res_samples_per_whl_sample)/res_samples_per_whl_sample)-1;
  index_last= (int)((end_interval-  res_samples_per_whl_sample)/res_samples_per_whl_sample)+1;
  // find the first whl value that can overlap with the interval
  if (index_first < 0){index_first=0;}
  if (index_last >= whl_lines) {index_last=whl_lines-1;}
    

    // loop with the whl data
  for(int i = index_first; i < index_last; i++)
    {
      if (x_whl[i] != -1.0)
	{
	  // get the begining of the period cover by this whl sample, in res value
	  res_value_for_whl_sample=(res_samples_per_whl_sample*i)+res_samples_per_whl_sample;
	  start_res_value=res_value_for_whl_sample-(res_samples_per_whl_sample/2); // start of whl sample
	  end_res_value=res_value_for_whl_sample+(res_samples_per_whl_sample/2); // end of whl sample

	  // start with the assumption that time to add is  = 0; as if outside the valid intervals
	  res_value_to_add=0;
	  // then add res_time if there are intervals between start_res_value and end_res_value
	  if(start_interval<end_res_value && end_interval>start_res_value) // need to add some time
	    {
	      // add the total interval time, and then remove what is not overlapping the whl sample
	      res_value_to_add=end_interval-start_interval; 
	      if (start_interval<start_res_value)
		{
		  res_value_to_add=res_value_to_add-(start_res_value-start_interval);
		}
	      if (end_interval>end_res_value)
		{
		  res_value_to_add=res_value_to_add-(end_interval-end_res_value);
		}
	   
	      // calculate the time in ms, and add it to the right bin of the occ map
	      time_to_add=ms_per_sample*((double)res_value_to_add/res_samples_per_whl_sample);
	      bin_x = (int) x_whl[i]/pixels_per_bin_x;
	      bin_y = (int) y_whl[i]/pixels_per_bin_y;

	      //cout <<  x_whl[i] << " " << bin_x << " " << y_whl[i] << " "  << bin_y << " " << time_to_add << '\n'; 
	      // check if it falls in the map
	      if ((bin_x<x_bins)&&(bin_y<y_bins))
		{
		  assert(((bin_x * y_bins) + bin_y) < (x_bins * y_bins));
		  map[(bin_x * y_bins) + bin_y]=
		    map[(bin_x * y_bins) + bin_y] +
		    time_to_add;
		}
	    }
	}
     }
 }


void occupancy_histogram(int x_bins, // num of bins x
			 double pixels_per_bin_x,
			 double *x_whl, 
			 int whl_lines, // num lines in whl data
			 double *map, // occupancy map
			 double ms_per_sample, // ms per sample for whl data
			 int *start_interval, // starts of the intervals in res value
			 int *end_interval, // ends of intervals in res value
			 int interval_lines, // number of intervals
			 int res_samples_per_whl_sample,
			 int num_repetitions // if the occupancy size is double, then add the value
			                     // twice at value/pixels_per_bin_x and value*2/pixels_per_bin_x
			 )
{
  /**********************************************************************
     Create the occupancy histogram
     Work like occupancy_map() but for 1d data
     This add  ms_per_sample for every valid whl value that is in 
     the intervals given valid whl values outside the intervals 
     will not be added to occupancy map.
     If a valid whl value is for a period outside intervals,
     the right proportion of time will be removed
    
     There is a minimum time that the animal has to 
     spend in a bin for it to be valid; see variable min_occ

     Bins that are on there own in space are removed.
  ************************************************************************/
  int min_occ = 20; // minimum time spent in a bin
  
  // variable to deal with the intervals
  int res_value_for_whl_sample; // time in res associated with a whl sample
  int start_res_value; // starting time of a whl sample in res value
  int end_res_value; // end time of a whl sample
  int res_value_to_add; // number of res inside the interval
  int interval_index=0;
  double time_to_add;
  int bin_x; // where to add the time in the map
  
  // set the map to 0
  for(int x = 0; x < x_bins; x++)
    {
      map[x] = 0;
    }
    
  // loop with the whl data
  for(int i = 0; i < whl_lines; i++)
    {
      if (x_whl[i] != -1.0)
	{
	  
	  // get the begining of the period cover by this whl sample, in res value
	  res_value_for_whl_sample=(res_samples_per_whl_sample*i)+res_samples_per_whl_sample;
	  start_res_value=res_value_for_whl_sample-(res_samples_per_whl_sample/2); // start of whl sample
	  end_res_value=res_value_for_whl_sample+(res_samples_per_whl_sample/2); // end of whl sample
	  // start with the assumption that time to add is  = 0; as if outside the valid intervals
	  res_value_to_add=0;
	  
	  // then add res_time if there are intervals between start_res_value and end_res_value
	  while(start_interval[interval_index]<end_res_value && interval_index<interval_lines)
	    {
	      if(end_interval[interval_index]>start_res_value) // need to add some time
		{
		  // add the total interval time, and then remove what is not overlapping the whl sample
		  res_value_to_add=end_interval[interval_index]-start_interval[interval_index]; 
		  
		  if (start_interval[interval_index]<start_res_value)
		    {
		      res_value_to_add=res_value_to_add-(start_res_value-start_interval[interval_index]);
		    }
		  if (end_interval[interval_index]>end_res_value)
		    {
		      res_value_to_add=res_value_to_add-(end_interval[interval_index]-end_res_value);
		    }
		}
	      interval_index++; // go to the next interval
	    }
	  interval_index--;
	  // calculate the time in ms, and add it to the right bin of the occ map
	  time_to_add=ms_per_sample*((double)res_value_to_add/res_samples_per_whl_sample);
	 
	  for (int j = 0; j < num_repetitions; j++)
	    {
	      bin_x = (int) x_whl[i]/pixels_per_bin_x + ((x_bins/num_repetitions)*j);
	      assert (bin_x < x_bins);
	      map[bin_x]=map[bin_x]+time_to_add;
	    }
	}
    }
  
  // set the bins that have less then min_occ ms
  for(int x = 0; x < x_bins; x++)
    {
      if ( map[x] <= min_occ)
	{
	  map[x] = -1.0;
	}
    }
}



bool spike_head_direction(string prog_name,
			  double *x_whl,
			  int whl_lines,
			  int *res,
			  int res_lines,
			  double *x_spike,
			  int res_samples_per_whl_sample)
{
  //////////////////////////////////////////////////////////
  //	Function to get the head direction of each spike
  ///////////////////////////////////////////////////////////// 
  int whl_index;
  int residual;
  double deg_diff;
  double corr_hd;
  for (int i = 0; i < res_lines; i++)
    {
      if (res[i] != -1.0)
	{
	  whl_index = (res[i] / res_samples_per_whl_sample) - 1;
	  if (whl_index >=  whl_lines || (whl_index < 0 && whl_index != -1))
	    {
	      cerr << prog_name << ": whl file is too small for some res value\n" << '\n';
	      cerr << "whl_line: " << whl_lines << "   spk time/res_samples_per_whl_sample: " 
		   << res[i]/res_samples_per_whl_sample << '\n';
	      cerr << "error from spike_position function" << '\n';
	    }
	  residual = res[i] % res_samples_per_whl_sample;
	  // spikes before the first frame capture
	  if (whl_index == -1)
	    {
	      x_spike[i] = x_whl[0];
	    }
	  // spikes between the first and last frame capture
	  if ((whl_index < whl_lines -1) && 
	      (whl_index != -1) && 
	      (x_whl[whl_index] != -1.0) &&
	      (x_whl[whl_index+1]!= -2))
	    {
	      // circular data
	      deg_diff=sqrt((x_whl[whl_index+1]-x_whl[whl_index])*
			    (x_whl[whl_index+1]-x_whl[whl_index]));
	      if (deg_diff <= 180)
		{
		  x_spike[i] =
		    x_whl[whl_index] +
		    ((x_whl[whl_index+1]- x_whl[whl_index])
		     /res_samples_per_whl_sample * residual);
		}
	      else // the difference is larger than 180
		{
		  if ( x_whl[whl_index+1] >= x_whl[whl_index])
		    {
		      corr_hd=x_whl[whl_index]+360;
		      x_spike[i] =  corr_hd +
			((x_whl[whl_index+1]- corr_hd)
			 /res_samples_per_whl_sample * residual);
		    }
		  
		  if ( x_whl[whl_index+1] < x_whl[whl_index])
		    {
		      corr_hd=x_whl[whl_index+1]+360;
		      x_spike[i] = x_whl[whl_index] +
			((corr_hd- x_whl[whl_index])
			 /res_samples_per_whl_sample * residual);
		    }
		  if ( x_spike[i] >= 360)
		    {
		      x_spike[i]= x_spike[i]-360;
		    }
		}
	    }
	  // if spikes after the last frame capture
	  if (whl_index == whl_lines -1)
	    {
	      x_spike[i] = x_whl[whl_index];
	    }
	  
	  
	  // cope with the -1 in whl
	  if (x_whl[whl_index] == -1.0 || x_whl[whl_index+1]==-1.0)
	    {
	      x_spike[i] = -1.0;
	    }
	}
      
      else // the res value was set at -1
	{
	  x_spike[i] = -1.0;
	}
    }
  return true;
}


bool spike_position(string prog_name,
		    double *x_whl,
		    double *y_whl,
		    int whl_lines,
		    int *res,
		    int res_lines,
		    double *x_spike,
		    double *y_spike,
		    int res_samples_per_whl_sample)
{
  //////////////////////////////////////////////////////////
  //	Function to get the position of each spike
  // assigned x_spike[] and y spike[]
  ///////////////////////////////////////////////////////////// 
  int whl_index;
  int residual;
  for (int i = 0; i < res_lines; i++)
    {
      if (res[i] != -1.0)
	{
	  whl_index = (res[i] / res_samples_per_whl_sample) - 1;
	  if (whl_index >=  whl_lines || (whl_index < 0 && whl_index != -1))
	    {
	      cerr << prog_name << ": whl file is too small for some res value\n" << '\n';
	      cerr << "whl_line: " << whl_lines << "   spk time/res_samples_per_whl_sample: " 
		   << res[i]/res_samples_per_whl_sample << '\n';
	      cerr << "error from spike_position function" << '\n';
	    }
	  residual = res[i] % res_samples_per_whl_sample;
	  // spikes before the first frame capture
	  if (whl_index == -1)
	    {
	      x_spike[i] = x_whl[0];
	      y_spike[i] = y_whl[0];
	    }
	  
	  // spikes between the first and last frame capture
	  if ((whl_index < whl_lines -1) && (whl_index != -1))
	    {
	      x_spike[i] =
		x_whl[whl_index] +
		((x_whl[whl_index+1]- x_whl[whl_index])
		 /res_samples_per_whl_sample * residual);
	      
	      y_spike[i] =
		y_whl[whl_index] +
		((y_whl[whl_index+1]- y_whl[whl_index])
		 /res_samples_per_whl_sample * residual);
	    }
	  
	  // if spikes after the last frame capture
	  if (whl_index == whl_lines -1)
	    {
	      x_spike[i] = x_whl[whl_index];
	      y_spike[i] = y_whl[whl_index];
	    }
	  
	  
	  // cope with the -1 in whl
	  if (x_whl[whl_index] == -1.0 || x_whl[whl_index+1]==-1.0)
	    {
	      x_spike[i] = -1.0;
	      y_spike[i] = -1.0;
	    }
	}
      
      else // the res value was set at -1
	{
	  x_spike[i] = -1.0;
	  y_spike[i] = -1.0;
	}
    }
  return true;
}

bool spike_head_direction(string prog_name, 
			  double *x_whl, 
			  int whl_lines, 
			  int *res, 
			  int res_lines, 
			  double *x_spike, 
			  int res_samples_per_whl_sample,
			  int* start_interval, 
			  int* end_interval, 
			  int interval_lines)
{
  // get the res index for the intervals
  int* start_interval_index;
  int* end_interval_index;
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
  // set all the spike position to -1
  set_array_to_value(x_spike,res_lines,-1.0);

  //loop for each interval and set the position when valid//
  int whl_index;
  int residual;
  double deg_diff,corr_hd;
  for (int k = 0; k < interval_lines; k++)
    {
      for (int i = start_interval_index[k]; i < end_interval_index[k]; i++)
	{
	  
	  if (res[i] != -1.0)
	    {
	      whl_index = (res[i] / res_samples_per_whl_sample) - 1;
	      if (whl_index >=  whl_lines || (whl_index < 0 && whl_index != -1))
		{
		  cerr << prog_name << ": whl file is too small for some res value\n" << '\n';
		  cerr << "whl_line: " << whl_lines << "   spk time/res_samples_per_whl_sample: " 
		       << res[i]/res_samples_per_whl_sample << '\n';
		  cerr << "error from spike_position function" << '\n';
		}
	      residual = res[i] % res_samples_per_whl_sample;
	      // spikes before the first frame capture
	      if (whl_index == -1)
		{
		  x_spike[i] = x_whl[0];
		}
	      
	      // spikes between the first and last frame capture
	      if ((whl_index < whl_lines -1) && 
		  (whl_index != -1) && 
		  (x_whl[whl_index] != -1.0) &&
		  (x_whl[whl_index+1]!= -2))
		{
		  // circular data
		  deg_diff=sqrt((x_whl[whl_index+1]-x_whl[whl_index])*
				(x_whl[whl_index+1]-x_whl[whl_index]));
		  if (deg_diff <= 180)
		    {
		      x_spike[i] =
			x_whl[whl_index] +
			((x_whl[whl_index+1]- x_whl[whl_index])
			 /res_samples_per_whl_sample * residual);
		    }
		  else // the difference is larger than 180
		    {
		      if ( x_whl[whl_index+1] >= x_whl[whl_index])
			{
			  corr_hd=x_whl[whl_index]+360;
			  x_spike[i] =  corr_hd +
			    ((x_whl[whl_index+1]- corr_hd)
			     /res_samples_per_whl_sample * residual);
			}
		      
		      if ( x_whl[whl_index+1] < x_whl[whl_index])
			{
			  corr_hd=x_whl[whl_index+1]+360;
			  x_spike[i] = x_whl[whl_index] +
			    ((corr_hd- x_whl[whl_index])
			     /res_samples_per_whl_sample * residual);
			}
		      if ( x_spike[i] >= 360)
			{
			  x_spike[i]= x_spike[i]-360;
			}
		    }
		}
	      // if spikes after the last frame capture
	      if (whl_index == whl_lines -1)
		{
		  x_spike[i] = x_whl[whl_index];
		}
	      
	      
	      // cope with the -1 in whl
	      if (x_whl[whl_index] == -1.0 || x_whl[whl_index+1]==-1.0)
		{
		  x_spike[i] = -1.0;
		}
	    }
	  
	  else // the res value was set at -1
	    {
	      x_spike[i] = -1.0;
	    }
	}
    }
  delete[] start_interval_index;
  delete[] end_interval_index;
  return true;
}
bool spike_position(string prog_name,
		    double *x_whl,
		    double *y_whl,
		    int whl_lines,
		    int *res,
		    int res_lines,
		    double *x_spike,
		    double *y_spike,
		    int res_samples_per_whl_sample,
		    int* start_interval,
		    int* end_interval,
		    int interval_lines)
{
  ///////////////////////////////////////////////////////////////////
  //	Function to get the position of each spike within intervals//
  ///////////////////////////////////////////////////////////////////

  // get the res index for the intervals
  int* start_interval_index;
  int* end_interval_index;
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
  // set all the spike position to -1
  set_array_to_value(x_spike,res_lines,-1.0);
  set_array_to_value(y_spike,res_lines,-1.0);

  //loop for each interval and set the position when valid//
  int whl_index;
  int residual;
    for (int k = 0; k < interval_lines; k++)
    {
      for (int i = start_interval_index[k]; i < end_interval_index[k]; i++)
	{
	  if (res[i] != -1.0)
	    {
	      whl_index = (res[i] / res_samples_per_whl_sample) - 1;
	      if (whl_index >=  whl_lines || (whl_index < 0 && whl_index != -1))
		{
		  cerr << prog_name << ": whl file is too small for some res value\n" << '\n';
		  cerr << "whl_line: " << whl_lines << "   spk time/res_samples_per_whl_sample: " 
		       << res[i]/res_samples_per_whl_sample << '\n';
		  cerr << "error from spike_position function" << '\n';
		}
	      residual = res[i] % res_samples_per_whl_sample;
	      // spikes before the first frame capture
	      if (whl_index == -1)
		{
		  x_spike[i] = x_whl[0];
		  y_spike[i] = y_whl[0];
		}
	      // spikes between the first and last frame capture
	      if ((whl_index < whl_lines -1) && (whl_index != -1))
		{
		  x_spike[i] =
		    x_whl[whl_index] +
		    ((x_whl[whl_index+1]- x_whl[whl_index])
		     /res_samples_per_whl_sample * residual);
		  
		  y_spike[i] =
		    y_whl[whl_index] +
		    ((y_whl[whl_index+1]- y_whl[whl_index])
		     /res_samples_per_whl_sample * residual);
		}
	      
	      // if spikes after the last frame capture
	      if (whl_index == whl_lines -1)
		{
		  x_spike[i] = x_whl[whl_index];
		  y_spike[i] = y_whl[whl_index];
		}
	      // cope with the -1 values from the whl file
	      if (x_whl[whl_index] == -1.0 || x_whl[whl_index+1]==-1.0)
		{
		  x_spike[i] = -1.0;
		  y_spike[i] = -1.0;
		}
	    }
	  else // the res value was set at -1
	    {
	      x_spike[i] = -1.0;
	      y_spike[i] = -1.0;
	    }
	}
    }
    delete[] start_interval_index;
    delete[] end_interval_index;
    return true;
}



bool spike_position(string prog_name,
		    double *x_whl,
		    int whl_lines,
		    int *res,
		    int res_lines,
		    double *x_spike,
		    int res_samples_per_whl_sample)
{
  //////////////////////////////////////////////////////////
  //	Function to get the linear position of each spike
  ///////////////////////////////////////////////////////////// 
  int whl_index;
  int residual;
  for (int i = 0; i < res_lines; i++)
    {
      if (res[i] != -1.0)
	{
	  whl_index = (res[i] / res_samples_per_whl_sample) - 1;
	  if (whl_index >=  whl_lines || (whl_index < 0 && whl_index != -1))
	    {
	      cerr << prog_name << ": whl file is too small for some res value\n" << '\n';
	      cerr << "whl_line: " << whl_lines << "   spk time/res_samples_per_whl_sample: " 
		   << res[i]/res_samples_per_whl_sample << '\n';
	      cerr << "error from spike_position function" << '\n';
	    }
	  residual = res[i] % res_samples_per_whl_sample;
	  // spikes before the first frame capture
	  if (whl_index == -1)
	    {
	      x_spike[i] = x_whl[0];
	    }
	  
	  // spikes between the first and last frame capture
	  if ((whl_index < whl_lines -1) && (whl_index != -1))
	    {
	      x_spike[i] =
		x_whl[whl_index] +
		((x_whl[whl_index+1]- x_whl[whl_index])
		 /res_samples_per_whl_sample * residual);
	    }
	  
	  // if spikes after the last frame capture
	  if (whl_index == whl_lines -1)
	    {
	      x_spike[i] = x_whl[whl_index];
	    }
	  
	  
	  // cope with the -1 in whl
	  if (x_whl[whl_index] == -1.0 || x_whl[whl_index+1]==-1.0)
	    {
	      x_spike[i] = -1.0;
	    }
	}
      
      else // the res value was set at -1
	{
	  x_spike[i] = -1.0;
	}
    }
  return true;
}

bool spike_position(string prog_name,
		    double *x_whl,
		    int whl_lines,
		    int *res,
		    int res_lines,
		    double *x_spike,
		    int res_samples_per_whl_sample,
		    int* start_interval,
		    int* end_interval,
		    int interval_lines)
{
  ///////////////////////////////////////////////////////////////////
  //	Function to get the position of each spike within intervals//
  ///////////////////////////////////////////////////////////////////

  // get the res index for the intervals
  int* start_interval_index;
  int* end_interval_index;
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
  // set all the spike position to -1
  set_array_to_value(x_spike,res_lines,-1.0);

  //loop for each interval and set the position when valid//
  int whl_index;
  int residual;
    for (int k = 0; k < interval_lines; k++)
    {
      for (int i = start_interval_index[k]; i < end_interval_index[k]; i++)
	{
	  if (res[i] != -1)
	    {
	      whl_index = (res[i] / res_samples_per_whl_sample) - 1;
	      if (whl_index >=  whl_lines || (whl_index < 0 && whl_index != -1))
		{
		  cerr << prog_name << ": whl file is too small for some res value\n" << '\n';
		  cerr << "whl_line: " << whl_lines << "   spk time/res_samples_per_whl_sample: " 
		       << res[i]/res_samples_per_whl_sample << '\n';
		  cerr << "error from spike_position function" << '\n';
		}
	      residual = res[i] % res_samples_per_whl_sample;
	      // spikes before the first frame capture
	      if (whl_index == -1)
		{
		  x_spike[i] = x_whl[0];
		}
	      // spikes between the first and last frame capture
	      if ((whl_index < whl_lines -1) && (whl_index != -1))
		{
		  x_spike[i] =
		    x_whl[whl_index] +
		    ((x_whl[whl_index+1]- x_whl[whl_index])
		     /res_samples_per_whl_sample * residual);
		  
		}
	      
	      // if spikes after the last frame capture
	      if (whl_index == whl_lines -1)
		{
		  x_spike[i] = x_whl[whl_index];
		}
	      // cope with the -1 values from the whl file
	      if (x_whl[whl_index] == -1.0 || x_whl[whl_index+1]==-1.0)
		{
		  x_spike[i] = -1.0;
		}
	    }
	  else // the res value was set at -1
	    {
	      x_spike[i] = -1.0;
	    }
	}
    }
    delete[] start_interval_index;
    delete[] end_interval_index;
    return true;
}


void update_spike_count_map (int x_bins,
			     int y_bins, 
			     double pixels_per_bin_x,
			     double pixels_per_bin_y,
			     int* map,
			     double *x_spike, 
			     double *y_spike,
			     int *res,
			     int *clu,
			     int res_lines,
			     int target_cell,
			     int start_interval,
			     int end_interval)
{
  /*********************************************
  function to update the spike count in a map
  using the data from one interval
  **********************************************/
  int bin_x, bin_y, total_bins;
  total_bins=y_bins*x_bins;
  for(int i = 0; i < res_lines; i++)
    {
      if (res[i] >= start_interval && res[i] < end_interval)
	{
	  if (clu[i]==target_cell)
	    {
	      if (x_spike[i] != -1.0)
		{
		  bin_x = (int) x_spike[i]/pixels_per_bin_x;
		  bin_y = (int) y_spike[i]/pixels_per_bin_y;
		  // check that this is in the map
		  if ((bin_x<x_bins)&&(bin_y<y_bins))
		    {
		      assert (((bin_x * y_bins) + bin_y) < total_bins);
		      map[((bin_x * y_bins) + bin_y)]++;
		    }
		}	  
	    }
	}
      if (res[i]>end_interval)
	{ // after the interval so can stop
	  return;
	}
    }
}

void firing_map_from_spike_count_and_occ_maps(int* spike_count_map,
					      double* occ_map,
					      double* fr_map,
					      int num_bins)
{
  for (int i = 0; i < num_bins; i++)
    {
      if (occ_map[i] == -1.0)
	{
	  fr_map[i] = -1.0;
	}
      else
	{
	  if (occ_map[i] == 0)
	    {
	      fr_map[i] = -1.0;
	    }
	  if (occ_map[i] != 0 && spike_count_map[i] != 0) // 
	    {
	      fr_map[i] = (double)spike_count_map[i]/((double)occ_map[i]/1000);
	    }
	  if (occ_map[i] != 0 && spike_count_map[i] == 0)
	    {
	      fr_map[i] = 0;
	    }
	}

    }
}
void get_limits_linear_field (int num_bins,
			      double* field,
			      int& start_x,
			      int& peak_x,
			      int& end_x,
			      double& max_fr,
			      int percent_of_peak_limit)
{
  // function to get the limit of a linear field
  // the function starts at the max fr and go both way
  // until it drops below the limit
  double limit_field;
  max_fr=find_max(num_bins,field);
  peak_x=find_max_index(num_bins,field);
  limit_field=max_fr*percent_of_peak_limit/100;
  start_x=0;
  end_x=num_bins-1;
  // find the start of the field
  for (int i = peak_x; i > 0; i--)
    {
      if(field[i]<limit_field)
	{
	  start_x=i;
	  i=0;
	}
    }
  // find the end of the field
  for (int i = peak_x; i < num_bins; i++)
    {
      if(field[i]<limit_field)
	{
	  end_x=i;
	  i=num_bins;
	}
    }

}



void create_place_field( int x_bins,
			 int y_bins, 
			 double pixels_per_bin_x,
			 double pixels_per_bin_y,
			 double *x_spike, 
			 double *y_spike,
			 int *clu,
			 int res_lines,
			 int target_cell,
			 double *occupancy_map,
			 double *place_field)
{
  /*******************************************************
    function to calculate the firing rate map of one cell
    needs an occupancy map and the x and y position
    of all the spikes
  *********************************************************/
  int total_bins = x_bins * y_bins;
  int bin_x;
  int bin_y;
  // set the place_field array to 0
  for (int i = 0; i < total_bins ; i++)
    {
      place_field[i] = 0;
    }
  
  // add the number of spikes in the place_field array
  for(int i = 0; i < res_lines; i++)
    {
      if (clu[i]==target_cell)
	{
	  if (x_spike[i] != -1.0)
	    {
	      bin_x = (int) x_spike[i]/pixels_per_bin_x;
	      bin_y = (int) y_spike[i]/pixels_per_bin_y;
	      // check that this is in the map
	      if ((bin_x<x_bins)&&(bin_y<y_bins))
		{
		  assert (((bin_x * y_bins) + bin_y) < total_bins);
		  place_field[((bin_x * y_bins) + bin_y)]++;
		}
	    }	  
	}
    }
  ////////////// get the firing rate for every bin////////////////
  for (int i = 0; i < total_bins; i++)
    {
      if (occupancy_map[i] == -1.0)
	{
	  place_field[i] = -1.0;
	}

      if (occupancy_map[i] != -1.0)
	{
	  if (place_field[i] != 0) // 
	    {
	      place_field[i] = (double)place_field[i]/((double)occupancy_map[i]/1000);
	    }
	}
    }
}


void spike_triggered_hd_histo(int num_bins,double degrees_per_bin, double *hd_spike,int& num_valid_spikes, int* res, int *clu, int res_lines, int target_cell1,int target_cell2, double *occupancy_map, double *histo, double min_isi_ms, double max_isi_ms, int res_sampling_rate)
{
/*******************************************************
    function to calculate the hd firing rate histo of one cell
    around the spikes of another cell

*********************************************************/
  int bin;
  int j;
  double relative_hd;
  int res_start_window, res_end_window;
  // set the histogram to 0
  for (int i = 0; i < num_bins ; i++)
    histo[i] = 0;
  num_valid_spikes=0;

  int min_isi_res=(int)(min_isi_ms*res_sampling_rate/1000);
  int max_isi_res=(int)(max_isi_ms*res_sampling_rate/1000);
  
    // add the spikes to the histogram
  for(int i = 0; i < res_lines; i++)
    {
      if (clu[i]==target_cell1&& res[i]!=-1&&hd_spike[i]!=-1.0)
	{

	  // add the spikes around this one that are within the time period
	  res_start_window=res[i]+min_isi_res;
	  res_end_window=res[i]+max_isi_res;


	  j=i+1;
	  while(res[j]<res_end_window&&j<res_lines) // for all spikes that come after res[i] and are smaller than res_end_window
	    {
	      // if spike of the same cell and res and position are valid
	      if(clu[j]==target_cell2&&res[j]>res_start_window&&res[j]!=-1.0&&hd_spike[j]!=-1.0)
		{
		  // get the relative position of the spike
		  relative_hd=hd_spike[j]-hd_spike[i];
		  if(relative_hd < -180) 
		    relative_hd=relative_hd+360;
		  if(relative_hd>=180)
		    relative_hd=relative_hd-360;
		  
		  bin = (int)((num_bins/2)+(relative_hd/degrees_per_bin));
		  
		  // check if it falls in the map
		  if (bin<num_bins)
		    {
		      num_valid_spikes++;
		      histo[bin]++;
		    }
		}
	      j++;
	    }
	}
    }
  ////////////// get the firing rate for every bin////////////////
  for (int i = 0; i < num_bins; i++)
    {
      if (occupancy_map[i] == -1.0)
	{
	  histo[i] = -1.0;
	}
      
      if (occupancy_map[i] != -1.0)
	{
	  if (histo[i] != 0) // 
	    {
	      histo[i] = (double)histo[i]/((double)occupancy_map[i]/1000);
	    }
	}
    }

  
}

void spike_triggered_hd_histo(int num_bins,double degrees_per_bin, double *hd_spike,int& num_valid_spikes, int* res, int *clu, int res_lines, int target_cell,double *occupancy_map, double *histo, double min_isi_ms, double max_isi_ms ,int res_sampling_rate)
{
  /*******************************************************
    function to calculate the hd firing rate histo of one cell
    around the spikes of same cell
  *********************************************************/
  int bin;
  int j;
  double relative_hd;
  int res_start_window, res_end_window;
  int num_reference_spikes;
  int min_isi_res=(int)(min_isi_ms*res_sampling_rate/1000);
  int max_isi_res=(int)(max_isi_ms*res_sampling_rate/1000);


  // set the histogram to 0
  for (int i = 0; i < num_bins ; i++)
    histo[i] = 0;
  num_valid_spikes=0;
  num_reference_spikes=0;
  // add the spikes to the histogram
  for(int i = 0; i < res_lines; i++)
    {
      if (clu[i]==target_cell&& res[i]!=-1&&hd_spike[i]!=-1.0)
	{
	  num_reference_spikes++;
	  // add the spikes around this one that are within the time period
	  res_start_window=res[i]+min_isi_res;
	  res_end_window=res[i]+max_isi_res;
	  // check for spikes that occurred after
	  j=i+1;
	  while(res[j]<res_end_window&&j<res_lines) // for all spikes that come after res[i] and are smaller than res_end_window
	    {
	      // if spike of the same cell and res and position are valid
	      if(clu[j]==target_cell&&res[j]>res_start_window&&res[j]!=-1.0&&hd_spike[j]!=-1.0)
		{
		  // get the relative position of the spike
		  relative_hd=hd_spike[j]-hd_spike[i];
		  if(relative_hd < -180) 
		    relative_hd=relative_hd+360;
		  if(relative_hd>=180)
		    relative_hd=relative_hd-360;
		  bin = (int)((num_bins/2)+(relative_hd/degrees_per_bin));
		  
		  // check if it falls in the map
		  if (bin<num_bins)
		    {
		      num_valid_spikes++;
		      histo[bin]++;
		    }
		}
	      j++;
	    }
	}
    }
  ////////////// get the firing rate for every bin////////////////
  for (int i = 0; i < num_bins; i++)
    {
      if (occupancy_map[i] == -1.0)
	{
	  histo[i] = -1.0;
	}
      
      if (occupancy_map[i] != -1.0)
	{
	  if (histo[i] != 0) // 
	    {
	      histo[i] = (double)histo[i]/((double)occupancy_map[i]/1000);
	    }
	}
    }
  
}



void reference_triggered_hd_histo(int num_bins,double degrees_per_bin, double *hd_spike,int& num_valid_spikes, int* resr, int* clur, double* hd_reference, int reference_lines, int* res, int *clu, int res_lines, int target_cell,double *occupancy_map, double *histo, double min_isi_ms, double max_isi_ms ,int res_sampling_rate)
{
  /*******************************************************
    function to calculate the hd firing rate histo of one cell
    around reference events associated with this cell
  *********************************************************/
  int bin;
  int j;
  double relative_hd;
  int res_start_window, res_end_window;
  int num_reference_spikes;
  int min_isi_res=(int)(min_isi_ms*res_sampling_rate/1000);
  int max_isi_res=(int)(max_isi_ms*res_sampling_rate/1000);


  // set the histogram to 0
  for (int i = 0; i < num_bins ; i++)
    histo[i] = 0;
  num_valid_spikes=0;
  num_reference_spikes=0;
  // add the spikes to the histogram
  for(int i = 0; i < reference_lines; i++)
    {
      if (clur[i]==target_cell&& resr[i]!=-1&&hd_reference[i]!=-1.0)
	{
	  num_reference_spikes++;

	  // add the spikes around this one that are within the time period
	  res_start_window=resr[i]+min_isi_res;
	  res_end_window=resr[i]+max_isi_res;

	  // move to the spikes in the res array that are larger than the start of window
	  j=0;
	  while(res[j]<res_start_window&&j<res_lines)
	    {j++;}
	  	  

	  // check for spikes that occurred after reference
	  while(res[j]<res_end_window&&j<res_lines) // for all spikes that come after res[i] and are smaller than res_end_window
	    {
	      // if spike of the same cell and res and position are valid
	      if(clu[j]==target_cell&&res[j]>res_start_window&&res[j]!=-1.0&&hd_spike[j]!=-1.0)
		{
		  // get the relative position of the spike
		  relative_hd=hd_spike[j]-hd_reference[i];
		  if(relative_hd < -180) 
		    relative_hd=relative_hd+360;
		  if(relative_hd>=180)
		    relative_hd=relative_hd-360;
		  bin = (int)((num_bins/2)+(relative_hd/degrees_per_bin));
		  
		  // check if it falls in the map
		  if (bin<num_bins)
		    {
		      num_valid_spikes++;
		      histo[bin]++;
		    }
		}
	      j++;
	    }
	}
    }
  ////////////// get the firing rate for every bin////////////////
  for (int i = 0; i < num_bins; i++)
    {
      if (occupancy_map[i] == -1.0)
	{
	  histo[i] = -1.0;
	}
      
      if (occupancy_map[i] != -1.0)
	{
	  if (histo[i] != 0) // 
	    {
	      histo[i] = (double)histo[i]/((double)occupancy_map[i]/1000);
	    }
	}
    }
}



void spike_triggered_place_map(int x_bins,
			       int y_bins, 
			       double pixels_per_bin_x, 
			       double pixels_per_bin_y, 
			       double *x_spike, 
			       double *y_spike, 
			       int* res, 
			       int *clu, 
			       int res_lines, 
			       int target_cell1, 
			       int target_cell2,
			       double *occupancy_map, 
			       double *place_map, 
			       double min_isi_ms,
			       double max_isi_ms,
			       int res_sampling_rate)
{
  /*******************************************************
    function to calculate the firing rate map of one cell
    needs an occupancy map and the x and y position
    of all the spikes
    
    the map is constructed relative to each spike.
  *********************************************************/
  int total_bins = x_bins * y_bins;
  int bin_x;
  int bin_y;
  int j;
  double relative_x, relative_y;
  int res_start_window, res_end_window;
  int min_isi_res=(int)(min_isi_ms*res_sampling_rate/1000);
  int max_isi_res=(int)(max_isi_ms*res_sampling_rate/1000);


  // set the place_field array to 0
  for (int i = 0; i < total_bins ; i++)
    {
      place_map[i] = 0;
    }
  
    // add the number of spikes in the place_field array
  for(int i = 0; i < res_lines; i++)
    {
      if (clu[i]==target_cell1&& res[i]!=-1&&x_spike[i]!=-1.0)
	{

	  // add the spikes around this one that are within the time period
	  res_start_window=res[i]+min_isi_res;
	  res_end_window=res[i]+max_isi_res;


	  j=i+1;
	  while(res[j]<res_end_window&&j<res_lines)
	    {
	      // if spike of the same cell and res and position are valid
	      if(clu[j]==target_cell2&&res[j]>res_start_window&&res[j]!=-1.0&&x_spike[j]!=-1.0)
		{
		  // get the relative position of the spike
		  relative_x=x_spike[j]-x_spike[i];
		  relative_y=y_spike[j]-y_spike[i];
		  // add spike, 0,0 is the middle of the map
		  bin_x = (int)((x_bins/2)+(relative_x/pixels_per_bin_x));
		  bin_y = (int)((y_bins/2)+(relative_y/pixels_per_bin_y));

		  // check if it falls in the map
		  if ((bin_x<x_bins)&&(bin_y<y_bins))
		    {
		      assert(((bin_x * y_bins) + bin_y) < (x_bins * y_bins));
		      place_map[(bin_x * y_bins) + bin_y]++;
		    }
		}
	      j++;
	    }
	}
    }
  ////////////// get the firing rate for every bin////////////////
  for (int i = 0; i < total_bins; i++)
    {
      if (occupancy_map[i] == -1.0)
	{
	  place_map[i] = -1.0;
	}
      
      if (occupancy_map[i] != -1.0)
	{
	  if (place_map[i] != 0) // 
	    {
	      place_map[i] = (double)place_map[i]/((double)occupancy_map[i]/1000);
	    }
	}
    }
}




void create_place_field_phase_band( int x_bins,
				    int y_bins, 
				    double pixels_per_bin_x,
				    double pixels_per_bin_y,
				    double *x_spike, 
				    double *y_spike,
				    int *clu,
				    int res_lines,
				    int target_cell,
				    double *occupancy_map,
				    double *place_field,
				    double min_phase,
				    double max_phase,
				    double* phase_spike)
{
  /*******************************************************
    function to calculate the firing rate map of one cell
    using only the spikes with a given phase
    needs an occupancy map and the x and y position,
    and the phase of all the spikes
  *********************************************************/
  int total_bins = x_bins * y_bins;
  int bin_x;
  int bin_y;
  // set the place_field array to 0
  for (int i = 0; i < total_bins ; i++)
    {
      place_field[i] = 0;
    }
  
  // add the number of spikes in the place_field array
  for(int i = 0; i < res_lines; i++)
    {
      if (clu[i]==target_cell)
	{
	  if (x_spike[i]!=-1.0 && phase_spike[i]>=min_phase && phase_spike[i]<max_phase)
	    {
	      bin_x = (int) x_spike[i]/pixels_per_bin_x;
	      bin_y = (int) y_spike[i]/pixels_per_bin_y;
	      // check that this is in the map
	      if ((bin_x<x_bins)&&(bin_y<y_bins))
		{
		  assert (((bin_x * y_bins) + bin_y) < total_bins);
		  place_field[((bin_x * y_bins) + bin_y)]++;
		}
	    }	  
	}
    }
  ////////////// get the firing rate for every bin////////////////
  for (int i = 0; i < total_bins; i++)
    {
      if (occupancy_map[i] == -1.0)
	{
	  place_field[i] = -1.0;
	}

      if (occupancy_map[i] != -1.0)
	{
	  if (place_field[i] != 0) // 
	    {
	      place_field[i] = (double)place_field[i]/((double)occupancy_map[i]/1000);
	    }
	}
    }
}


void create_place_field_linear( int x_bins,
				double pixels_per_bin, 
				double *x_spike, 
				int *clu,
				int res_lines,
				int target_cell,
				double *occupancy_map,
				double *place_field,
				int num_repetitions)
{
  /*********************************************************
  function to calculate the linear place field of one cell
  *********************************************************/
  int total_bins = x_bins;
  int bin_x;
  // set the spike array to 0
  set_array_to_value(place_field,total_bins,0);
  
  // add the number of spikes for each bin
  for(int i = 0; i <res_lines; i++)
    {
      if (clu[i]==target_cell)
	{
	  if (x_spike[i] != -1.0)
	    {
	      for (int j = 0; j < num_repetitions; j++)
		{
		  bin_x = (int) x_spike[i]/pixels_per_bin + ((x_bins/num_repetitions)*j);
		  assert (bin_x < total_bins);
		  place_field[bin_x]++;
		}
	    }	  
	}
    }
  ////////////// get the firing rate for every bin////////////////
  for (int i = 0; i < total_bins; i++)
    {
      if (occupancy_map[i] == -1.0)
	{
	  place_field[i] = -1.0;
	}
      
      if (occupancy_map[i] != -1.0)
	{
	  if (place_field[i] != 0)
	    {
	      place_field[i] = (double)place_field[i]/((double)occupancy_map[i]/1000);
	    }
	}
    }
}
void create_spatio_temporal_map( int x_bins, // the number of bins for the position
				 int y_bins, // the number of bins for the degree (total with repetition)
				 double pixels_per_bin, // for the x axis
				 int deg_per_bin, // for the y axis
				 double *x_spike, 
				 double *deg_spike,
				 int *clu,
				 int res_lines,
				 int target_cell,
				 double *occupancy_map,
				 double *map,
				 int repetitions // number of time degree from 0 to 360 are plotted
				 )
{
  /*******************************************************
    function to calculate the spatio-temporal map for one cell
    needs an occupancy map and the x position and the phase
    of all the spikes
  *********************************************************/
  int total_bins = x_bins * y_bins;
  int bin_x;
  int bin_y;
  // set the place_field array to 0
  for (int i = 0; i < total_bins ; i++)
    {
      map[i] = 0;
    }
  // add the number of spikes in the map array
  for(int i = 0; i < res_lines; i++)
    {
      if (clu[i]==target_cell)
	{
	  if (x_spike[i] != -1.0 && deg_spike[i] != -1.0)
	    {
	      bin_x = (int)x_spike[i]/pixels_per_bin;
	      for (int j  = 0; j < repetitions; j++) // add the spike for each repetition
		{
		  bin_y = (int)((deg_spike[i]+(360*j))/deg_per_bin);
		  assert(((bin_x * y_bins) + bin_y) < total_bins);
		  map[((bin_x * y_bins) + bin_y)]++;		  
		}
	    }	  
	}
    }
  ////////////// get the firing rate for every bin////////////////
  for (int i = 0; i < total_bins; i++)
    {
      if (occupancy_map[i] == -1.0)
	{
	  map[i] = -1.0;
	}
      if (occupancy_map[i] != -1.0)
	{
	  if (map[i] != 0) // 
	    {
	      map[i] = (double)map[i]/((double)occupancy_map[i]/1000);
	    }
	}
    }
}

///////////////////////////////////////////////
// Function to get the speed from a whl file //
///////////////////////////////////////////////
void speed_from_whl(double* x_whl,
		    double* y_whl,
		    double* speed,
		    int whl_lines,
		    int look_back_max,
		    int look_ahead_max,
		    double px_per_cm,
		    int res_sampling_rate, // ex 20 000
		    int res_samples_per_whl_sample) // ex 512
{
  double samples_per_sec=(double)res_sampling_rate/(double)res_samples_per_whl_sample;
  int after_distance = 0;
  int before_distance = 0;
  int before_index=0;
  int after_index=0;
  double diff_x;
  double diff_y;
  double distance_px;
  double distance_cm;
  for (int i = 0; i < whl_lines; i++)
   {
     if ( x_whl[i] == -1.0 || y_whl[i] == -1.0)
       {
	 speed[i]=-1.0;
       }
     else
       {
	 after_index=i;
	 after_distance=0;
	 before_index=i;
	 before_distance=0;

	 // look after except if the last value in whl
	 if (i < whl_lines-1)
	   {
	     // look if valid ok after
	     do
	       {
		 after_index++;
		 after_distance++;
	       } while ((x_whl[after_index] == -1.0) && 
			(after_distance < look_ahead_max) &&
			(after_index < whl_lines));
	   }
	 // look before except if the first value in whl
	 if ( i > 0)
	   {
	     // look if valid ok before
	     do
	       {
		 before_index--;
		 before_distance++;
	       } while ((x_whl[before_index] == -1.0) && 
			(before_distance < look_back_max) &&
			(before_index >= 0));
	   }

	  if(x_whl[before_index] != -1.0 && x_whl[after_index] != -1.0)
	   {
	     // get the distance between current and after
	     diff_x = sqrt(pow((x_whl[before_index] - x_whl[after_index]),2)); // distance px x
	     diff_y = sqrt(pow((y_whl[before_index] - y_whl[after_index]),2)); // distance px y
	     distance_px = diff_x*diff_x + diff_y*diff_y; // pythagoras
	     distance_px = sqrt(distance_px)/ (after_distance+before_distance); //  pythagoras + ahead or back
	     distance_cm = distance_px/px_per_cm; // in cm
	     speed[i] = distance_cm*samples_per_sec;
	   }
	  else
	    {
	      speed[i] = -1.0;
	    }
       }
   }
}
void angular_velocity_from_whd(double* hd, double* angular_velocity, int whl_lines, int look_back_max, int look_ahead_max, int res_sampling_rate, int res_samples_per_whl_sample)
{
  double samples_per_sec=(double)res_sampling_rate/(double)res_samples_per_whl_sample;
  int after_distance = 0;
  int before_distance = 0;
  int before_index=0;
  int after_index=0;
  double diff_deg;
  for (int i = 0; i < whl_lines; i++)
   {
     if ( hd[i] == -1.0)
       {
	 angular_velocity[i]=-1.0;
       }
     else
       {
	 after_index=i;
	 after_distance=0;
	 before_index=i;
	 before_distance=0;

	 // look after except if the last value in whl
	 if (i < whl_lines-1)
	   {
	     // look if valid ok after
	     do
	       {
		 after_index++;
		 after_distance++;
	       } while ((hd[after_index] == -1.0) && 
			(after_distance < look_ahead_max) &&
			(after_index < whl_lines));
	   }
	 // look before except if the first value in whl
	 if ( i > 0)
	   {
	     // look if valid ok before
	     do
	       {
		 before_index--;
		 before_distance++;
	       } while ((hd[before_index] == -1.0) && 
			(before_distance < look_back_max) &&
			(before_index >= 0));
	   }

	  if(hd[before_index] != -1.0 && hd[after_index] != -1.0)
	   {
	     //get the difference in degrees
	     if(hd[after_index]>hd[before_index])
	       {
		 diff_deg=hd[after_index]-hd[before_index];
		 if(diff_deg>180)
		   diff_deg=360-diff_deg;
	       }
	     else
	       {
		 diff_deg=hd[before_index]-hd[after_index];
		 if(diff_deg>180)
		   diff_deg=360-diff_deg;
	       }
	     diff_deg=diff_deg/(after_distance+before_distance); // take into account time before and after, so we get deg per sample
	     angular_velocity[i] = diff_deg*samples_per_sec;
	   }
	  else
	    {
	      angular_velocity[i] = -1.0;
	    }
       }
   }
}






void speed_from_position(double* x, double* y, double* speed, int lines, int look_back_max, int look_ahead_max, double px_per_cm, double sampling_rate)
{
  int after_distance = 0;
  int before_distance = 0;
  int before_index=0;
  int after_index=0;
  double diff_x;
  double diff_y;
  double distance_px;
  double distance_cm;
  for (int i = 0; i < lines; i++)
   {
     if ( x[i] == -1.0 || y[i] == -1.0)
       {
	 speed[i]=-1.0;
       }
     else
       {
	 after_index=i;
	 after_distance=0;
	 before_index=i;
	 before_distance=0;

	 // look after except if the last value in whl
	 if (i < lines-1)
	   {
	     // look if valid ok after
	     do
	       {
		 after_index++;
		 after_distance++;
	       } while ((x[after_index] == -1.0) && 
			(after_distance < look_ahead_max) &&
			(after_index < lines));
	   }
	 // look before except if the first value in whl
	 if ( i > 0)
	   {
	     // look if valid ok before
	     do
	       {
		 before_index--;
		 before_distance++;
	       } while ((x[before_index] == -1.0) && 
			(before_distance < look_back_max) &&
			(before_index >= 0));
	   }

	  if(x[before_index] != -1.0 && x[after_index] != -1.0)
	   {
	     // get the distance between current and after
	     diff_x = sqrt(pow((x[before_index] - x[after_index]),2)); // distance px x
	     diff_y = sqrt(pow((y[before_index] - y[after_index]),2)); // distance px y
	     distance_px = diff_x*diff_x + diff_y*diff_y; // pythagoras
	     distance_px = sqrt(distance_px)/ (after_distance+before_distance); //  pythagoras + ahead or back
	     distance_cm = distance_px/px_per_cm; // in cm
	     speed[i] = distance_cm*sampling_rate;
	   }
	  else
	    {
	      speed[i] = -1.0;
	    }
       }
   }  
}






















///////////////////////////////////////////////
// Function to get the speed from a whl file //
///////////////////////////////////////////////
void speed_from_whl(double* x_whl,
		    double* speed,
		    int whl_lines,
		    int look_back_max,
		    int look_ahead_max,
		    double px_per_cm,
		    int res_sampling_rate, // ex 20 000
		    int res_samples_per_whl_sample) // ex 512
{
  double samples_per_sec=(double)res_sampling_rate/(double)res_samples_per_whl_sample;
  int after_distance = 0;
  int before_distance = 0;
  int before_index=0;
  int after_index=0;
  double diff_x;
  double distance_px;
  double distance_cm;
  for (int i = 0; i < whl_lines; i++)
    {
      if ( x_whl[i] == -1.0)
	{
	  speed[i]=-1.0;
	}
      else
	{
	  after_index=i;
	  after_distance=0;
	  before_index=i;
	  before_distance=0;

	  // look after except if the last value in whl
	  if (i < whl_lines-1)
	   {
	     // look if valid ok after
	     do
	       {
		 after_index++;
		 after_distance++;
	       } while ((x_whl[after_index] == -1.0) && 
			(after_distance < look_ahead_max) &&
			(after_index < whl_lines));
	   }
	  // look before except if the first value in whl
	  if ( i > 0)
	    {
	      // look if valid ok before
	      do
		{
		  before_index--;
		  before_distance++;
		} while ((x_whl[before_index] == -1.0) && 
			 (before_distance < look_back_max) &&
			 (before_index >= 0));
	    }
	  if(x_whl[before_index] != -1.0 && x_whl[after_index] != -1.0)
	   {
	     // get the distance between current and after
	     diff_x = sqrt(pow((x_whl[before_index] - x_whl[after_index]),2)); // distance px x
	     distance_px = sqrt(diff_x*diff_x);
	     distance_px = distance_px/(after_distance+before_distance); //  ahead or back
	     distance_cm = distance_px/px_per_cm; // in cm
	     speed[i] = distance_cm*samples_per_sec;
	   }
	  else
	    {
	      speed[i] = -1.0;
	    }
	}
    }
}


double hux_heading(double delta_x, double delta_y)
{
  /*********************mHux_Heading*************************************
 - calculate: heading from change in x-position & y-position
 - requires: xchange (x), ychange (y)
 - returns: angle (0-359, 0=east, 90=north, 180=west, 270=south)
************************************************************************/
  double angle;
  if(delta_x==0)
    {
      if(delta_y==0) return(0);
      else if(delta_y>0) return(90);
      else return(270);
    }
  else if(delta_y==0)
    {
      if(delta_x<0) return(180);
      else return(0);
    }
  else 
    {
      angle = atanf(delta_y/delta_x)*57.29577951308232087685; /* 57.295... = 180/pi */
      if(delta_x<0) angle+=180;
      else if (delta_x>0&&delta_y<0) angle+=360;
      return(angle);
    }
}


void create_spatial_autocorrelation_map(string prog_name,
					double *one_place, // pointer to one place field map
					double *one_auto, // pointer to one spatial autocorrelation map
					int x_bins_place_map, // x size of the place field map (num bins)
					int y_bins_place_map, // y size of the place field map
					int x_bins_auto_map, // x size of the autocorrelation map
					int y_bins_auto_map, // y size of the autocorreltion map
					int min_for_correlation) // minimum of valid values to do the correlation
{
/*************************************************************
 funciton to do the spatial autocorrelation for a place firing
map. 

 one_place should have a size = x_bins_place_map*y_bins_place_map
 x_bins_auto_map should = (x_bins_place_map*2)+1
 y_bins_auto_map should = (y_bins_place_map*2)+1
 one_auto should have a size =  x_bins_auto_map * y_bins_auto_map

*************************************************************/
  int min_x_offset = 0 - x_bins_place_map;
  int max_x_offset = x_bins_place_map;
  int min_y_offset = 0 - y_bins_place_map;
  int max_y_offset = y_bins_place_map;
  int mid_x = x_bins_place_map; // mid x value in autocorrelation
  int mid_y = y_bins_place_map; // min y value in autocorrelation
  int auto_x;
  int auto_y;
  int index_1;
  int index_2;
  int index_auto;
  int total_bins_place_map = x_bins_place_map * y_bins_place_map;
  int total_bins_auto_map = x_bins_auto_map * y_bins_auto_map;
  int offset_x;
  int offset_y;
 
  int n;
  double r;

  double* value_1_correlation;
  double* value_2_correlation;
  value_1_correlation = new double [total_bins_place_map];
  value_2_correlation = new double [total_bins_place_map];
  // set the auto_place map to -2, this is the invalid value, correlation range from -1 to 1
  for (int i = 0; i < total_bins_auto_map ; i++)
    {
      one_auto[i] = -2;
    }
  // loop for all possible lags in the x axis
  for (int x_off = min_x_offset; x_off <= max_x_offset; x_off++)
    {
      // loop for all possible lags in the y axis
      for (int y_off = min_y_offset; y_off <= max_y_offset; y_off++ )
	{
	  // for all the possible lags, calculate the following values
	  n = 0;  // number of valid lags to do the correlation for this offset
	  r = 0;  // r value of the correlation
	  // loop for all bins in the place map
	  for(int x = 0; x < x_bins_place_map; x++)
	    {
	      for(int y = 0; y < y_bins_place_map; y++)
		{
		  offset_x = x+x_off;
		  offset_y = y+y_off;
		  if ((offset_x >=0 && offset_x < x_bins_place_map) && (offset_y >= 0 && offset_y < y_bins_place_map))
		    {
		      index_1 = (x*y_bins_place_map) + y; // that is the index for the current bin in the place firing rate map
		      index_2 = ((offset_x)*y_bins_place_map)+(offset_y); // that is the index in the offset bin relative to the current bin
		      if (one_place[index_1]!=-1.0 &&one_place[index_2]!=-1.0) // -1 is the invalid value in the place firing rate map, only take into account the data if not invalid value 
			{
			  // copy the value into 2 vectors for the correlation
			  value_1_correlation[n]=one_place[index_1];
			  value_2_correlation[n]=one_place[index_2];
			  n++; 
			}
		    }
		}   
	    }
	  // if enough valid data to calculate the r value, if not the value for this lag will stay -2 
	  if ( n > min_for_correlation)
	    {
	      // calculate a correlation
	      r = correlation(prog_name,value_1_correlation,value_2_correlation,n,-1.0);
	      auto_x = mid_x + x_off;
	      auto_y = mid_y + y_off;
	      index_auto= (auto_x*y_bins_auto_map)+auto_y;
	      assert(index_auto>=0 && index_auto < total_bins_auto_map);
	      one_auto[index_auto]=r;
	    }
	}
    }
  delete[] value_1_correlation;
  delete[] value_2_correlation;
}
void spatial_crosscorrelation_map(string prog_name,double *map_1,double *map_2, double *crosscorrelation, int x_bins_place_map,int y_bins_place_map,int x_bins_cross_map,int y_bins_cross_map,int min_for_correlation)
{
/*************************************************************
 funciton to do the spatial crosscorrelation for two place firing
map. 
map_1 and map_2 should have a size = x_bins_place_map*y_bins_place_map
 x_bins_auto_map should = (x_bins_place_map*2)+1
 y_bins_auto_map should = (y_bins_place_map*2)+1
 crosscorrelation should have a size =  x_bins_auto_map * y_bins_auto_map

*************************************************************/
  int min_x_offset = 0 - x_bins_place_map;
  int max_x_offset = x_bins_place_map;
  int min_y_offset = 0 - y_bins_place_map;
  int max_y_offset = y_bins_place_map;
  int mid_x = x_bins_place_map; // mid x value in crosscorrelation
  int mid_y = y_bins_place_map; // min y value in crosscorrelation
  int cross_x;
  int cross_y;
  int index_1;
  int index_2;
  int index_cross;
  int total_bins_place_map = x_bins_place_map * y_bins_place_map;
  int total_bins_cross_map = x_bins_cross_map * y_bins_cross_map;
  int offset_x;
  int offset_y;
  int n;
  double r;

  double* value_1_correlation;
  double* value_2_correlation;


  
  value_1_correlation = new double [total_bins_place_map];
  value_2_correlation = new double [total_bins_place_map];
  // set the cross_place map to -2, this is the invalid value, correlation range from -1 to 1
  for (int i = 0; i < total_bins_cross_map ; i++)
    {
      crosscorrelation[i] = -2;
    }
  // loop for all possible lags in the x axis
  for (int x_off = min_x_offset; x_off <= max_x_offset; x_off++)
    {
      // loop for all possible lags in the y axis
      for (int y_off = min_y_offset; y_off <= max_y_offset; y_off++ )
	{
	  // for all the possible lags, calculate the following values
	  n = 0;  // number of valid lags to do the correlation for this offset
	  r = 0;  // r value of the correlation
	  // loop for all bins in the place map
	  for(int x = 0; x < x_bins_place_map; x++)
	    {
	      for(int y = 0; y < y_bins_place_map; y++)
		{
		  offset_x = x+x_off;
		  offset_y = y+y_off;
		  if ((offset_x >=0 && offset_x < x_bins_place_map) && (offset_y >= 0 && offset_y < y_bins_place_map))
		    {
		      index_1 = (x*y_bins_place_map) + y; // that is the index for the current bin in the place firing rate map
		      index_2 = ((offset_x)*y_bins_place_map)+(offset_y); // that is the index in the offset bin relative to the current bin
		      assert(index_1>=0 && index_1 < total_bins_place_map);
		      assert(index_2>=0 && index_2 < total_bins_place_map);
		      if (map_1[index_1]!=-1.0 && map_2[index_2]!=-1.0) // -1 is the invalid value in the place firing rate map, consider if not invalid value 
		     	{
			  // copy the value into 2 vectors for the correlation
			  value_1_correlation[n]=map_1[index_1];
			  value_2_correlation[n]=map_2[index_2];
			  n++; 
			}
		    }
		}   
	    }
	  
	  // if enough valid data to calculate the r value, if not the value for this lag will stay -2 
	  if ( n > min_for_correlation)
	    {
	      // calculate a correlation
	      assert(n<total_bins_place_map);
	      r = correlation(prog_name,value_1_correlation,value_2_correlation,n,-1.0);
	      cross_x = mid_x + x_off;
	      cross_y = mid_y + y_off;
	      index_cross= (cross_x*y_bins_cross_map)+cross_y;
	      assert(index_cross>=0 && index_cross < total_bins_cross_map);
	      crosscorrelation[index_cross]=r;
	    }
	}
    }
  delete[] value_1_correlation;
  delete[] value_2_correlation;
}


bool map_rotate(string prog_name,
		double* map,
		int x_bins,
		int y_bins,
		double deg,
		double invalid)
{
  //function to rotate a map around the middle of it
  int x;
  int y;
  double hypo;
  int x_adjacent=0;
  int y_opposite=0;
  double old_angle;
  double new_angle; // deg
  double new_angle_radian; //radians
  int new_index;
  int mid_x=x_bins/2;
  int mid_y=y_bins/2;
  int map_size=x_bins*y_bins;
  double* new_map;
  
  if (deg < 0 || deg > 360)
    {
      cerr << prog_name << ": deg needs to be between 0 and 360 in map_rotate\n"
	   << "It was " << deg << "\n";
      return 1;
    }
  new_map = new double [map_size];
  // set the new map to invalid
  set_array_to_value(new_map,map_size,invalid);

  // do the rotation
  for (int i = 0; i < map_size; i++)
    {
      get_x_and_y_bin_from_index(x_bins,
				 y_bins,
				 i,
				 x,
				 y);

      
      // relative to center
      x=x-mid_x;
      y=y-mid_y;
      hypo=sqrt(x*x+y*y);
      old_angle=hux_heading(x,y);
      new_angle=old_angle+deg;
      if (new_angle >= 360)
	{
	  new_angle = new_angle -360;
	}
      new_angle_radian=degree_to_radian(new_angle);
      
      // now we need the angle from 0 to M_PI/2 (90 deg)
      while (new_angle_radian > M_PI/2)
	{
	  new_angle_radian= new_angle_radian-M_PI/2;
	}
      
      // set the new coordinates for the pixel
      // add .5 and transform to int to round up to closest integer
      if (new_angle == 0)
	{
	  x_adjacent=(int)(hypo+0.5);
	  y_opposite=0;
	}
      if (new_angle > 0 && new_angle < 90)
	{
	  x_adjacent=(int)((cos(new_angle_radian)*hypo)+.5);
	  y_opposite=(int)((sin(new_angle_radian)*hypo)+.5);
	}
      if (new_angle == 90)
	{
	  x_adjacent=0;
	  y_opposite=(int)(hypo+.5);
	}
      if (new_angle > 90 && new_angle < 180)
	{
	  x_adjacent=0-(int)((cos(M_PI/2-new_angle_radian)*hypo)+.5);
	  y_opposite=(int)((sin(M_PI/2-new_angle_radian)*hypo)+.5);
	}
      if (new_angle == 180)
	{
	  x_adjacent=0-(int)(hypo+.5);
	  y_opposite=0;
	}
      if (new_angle > 180 && new_angle < 270)
	{
	  x_adjacent=0-(int)((cos(new_angle_radian)*hypo)+.5);
	  y_opposite=0-(int)((sin(new_angle_radian)*hypo)+.5);
	}
      if (new_angle == 270)
	{
	  x_adjacent=0;
	  y_opposite=0-(int)(hypo+.5);
	}
      if (new_angle > 270 && new_angle < 360)
	{
	  x_adjacent=(int)((cos(M_PI/2-new_angle_radian)*hypo)+.5);
	  y_opposite=0-(int)((sin(M_PI/2-new_angle_radian)*hypo)+.5);
	}

      // add the value of the center to the rotated coordinates
      x_adjacent=x_adjacent+mid_x;
      y_opposite=y_opposite+mid_y;
     
      // get the index of the bin in the array
      if (x_adjacent >= 0 && x_adjacent < x_bins && y_opposite>=0 && y_opposite < y_bins)
	{
	  new_index=get_index_from_x_and_y_bin(x_bins,
					       y_bins,
					       x_adjacent,
					       y_opposite);
	  new_map[new_index]=map[i];
       	}
      
    }
  for (int i = 0; i < map_size; i++)
    { map[i]=new_map[i];}
  delete[] new_map;
  return true;
}

int get_number_fields_1d(string prog_name,
			 double* one_map_pointer,
			 int map_size, 
			 int min_bins_in_field,
			 double percent_threshold_field,
			 double min_peak_field)
{
  double max_fr;
  double* map_copy;
  double threshold_hz;
  int min_x_field,max_x_field, peak_location;
  double peak_field;
  double num_fields=0;

  // make a copy of the original map
  if(map_size<=0)
    {
      cerr << prog_name << " in get_number_fields_1d: map_size <0\n";
      return -1;
    }
  map_copy = new double[map_size];
  for(int i = 0; i < map_size; i++)
    map_copy[i]=one_map_pointer[i];
  
  //get the peak firing rate in the map
  max_fr=find_max(map_size,map_copy);
  while(max_fr>=min_peak_field)
    {
      threshold_hz = max_fr*percent_threshold_field/100;
      detect_one_field(map_copy,
  		       map_size,
  		       min_bins_in_field,
  		       threshold_hz,
  		       min_peak_field, // to set border of field to -1 if higher than possible peak
  		       min_x_field,
  		       max_x_field,
  		       peak_location,
  		       peak_field,
  		       -1.0);
      if (min_x_field != -1)
  	{
  	  num_fields++;
  	}
      max_fr=find_max(map_size,map_copy);
    }
  delete[] map_copy;
  return num_fields;
}
bool get_data_fields_1d(string prog_name, double* one_map_pointer, int map_size, int min_bins_in_field, double percent_threshold_field, double min_peak_field, double* low_field_limit,double* high_field_limit,double* peak_fr_field,double* field_peak_x,int num_fields, double* x_whl, int whl_lines,double pixels_per_bin_x, int* res, int* clu, int res_lines, int target_cell, int res_samples_per_whl_sample,double ms_per_sample, int* start_interval, int* end_interval,int interval_lines)
{
  double max_fr;
  double* map_copy;
  double threshold_hz;
  int min_x_field,max_x_field, peak_location;
  double peak_field;
  int n_fields=0;
  int bin_margin_in_field_detection=12;
  int max_x = 100; // for each cell is rescaled for map
  int num_bins_field = 20;
  int pixels_per_bin_field = max_x/num_bins_field;
  double* one_field;
  double* all_fields;
  double* x_whl_field;
  double* x_spike;
  double* occ_map_field;
  // make a copy of the original map
  if(map_size<=0)
    {
      cerr << prog_name << " in get_data_fields_1d: map_size <0\n";
      return false;
    }
  if(num_fields<=0)
    {
      cerr << prog_name << " in get_data_fields_1d: num_fields<=0\n";
      return false;
    }

  map_copy = new double[map_size];
  for(int i = 0; i < map_size; i++)
    map_copy[i]=one_map_pointer[i];

  max_fr=find_max(map_size,map_copy);
  while(max_fr>=min_peak_field)
    {
      threshold_hz = max_fr*percent_threshold_field/100;
      detect_one_field(map_copy,
		       map_size,
		       min_bins_in_field,
		       threshold_hz,
		       min_peak_field, 
		       min_x_field,
		       max_x_field,
		       peak_location,
		       peak_field,
		       -1.0);
      if (min_x_field != -1) // a field was detected
	{
	  // get the limit with a bin of margin so that we can look at the field with higher resolution
	  if (min_x_field> bin_margin_in_field_detection)
	    { 
	      low_field_limit[n_fields]= (min_x_field- bin_margin_in_field_detection)*pixels_per_bin_x; // put a margin of 1 bins
	    }
	  else
	    { 
	      low_field_limit[n_fields]= 0;
	    }
	  if ( max_x_field < map_size- bin_margin_in_field_detection-1)
	    {
	      high_field_limit[n_fields]=(max_x_field+ bin_margin_in_field_detection)*pixels_per_bin_x; // put a margin of 1 bins
	    }
	  else
	    {
	      high_field_limit[n_fields]=(map_size-1)*pixels_per_bin_x;
	    }
	  peak_fr_field[n_fields]=peak_field;
	  field_peak_x[n_fields]=(peak_location*pixels_per_bin_x)+pixels_per_bin_x/2; // mid of the bin
	  n_fields++;
	  if(n_fields>num_fields)
	    {
	      cerr << prog_name << " in get_data_fields_1d: too many fields detected\n";
	      return false;
	    }
	}
      max_fr=find_max(map_size,map_copy);
    }

  if(n_fields!=num_fields)
    {
      cerr << prog_name << " in get_data_fields_1d: number of observed fields is not what was expected\n";
      return false;
    }


  // step 2, 
  // now we have the limit of each field, make a histogram only with the data from the field
  // and a small margin of  "bin_margin_in_field_detection" bins before and after when possible
  
  all_fields = new double [num_fields*num_bins_field];
  x_whl_field = new double [whl_lines];
  x_spike = new double [res_lines];
  occ_map_field= new double[num_bins_field];
  for (int i = 0; i < num_fields; i++)
    {
      one_field = all_fields + (i*num_bins_field);
      // keep only field values and scale to 0-100
      for (int j = 0; j < whl_lines; j++)
	{
	  if (x_whl[j]>low_field_limit[i]&&x_whl[j]<high_field_limit[i])
	    {x_whl_field[j]=(x_whl[j]-low_field_limit[i])/(high_field_limit[i]-low_field_limit[i])*max_x;}
	  else
	    { x_whl_field[j]=-1;}
	}
      // reset the spike position, to the new whl file value
      spike_position(prog_name,
		     x_whl_field,
		     whl_lines,
		     res,
		     res_lines,
		     x_spike,
		     res_samples_per_whl_sample,
		     start_interval,
		     end_interval,
		     interval_lines);
      

      // make an occupancy map in the field
      occupancy_histogram(num_bins_field, // num of bins x
			  pixels_per_bin_field,
			  x_whl_field, 
			  whl_lines, // num lines in whl data
			  occ_map_field, // occupancy map
			  ms_per_sample, // ms per sample for whl data
			  start_interval, // starts of the intervals in res value
			  end_interval, // ends of intervals in res value
			  interval_lines, // number of intervals
			  res_samples_per_whl_sample,
			  1); // because no repetition on the position axis

      // smooth occupancy map
      smooth_double_gaussian(prog_name,occ_map_field, num_bins_field,2,-1.0);
	     
      create_place_field_linear(num_bins_field,
				pixels_per_bin_field,
				x_spike, 
				clu,
				res_lines,
				target_cell,
				occ_map_field,
				one_field,
				1);
      /// smooth the field
      smooth_double_gaussian(prog_name,one_field, num_bins_field,2,-1.0);

      //      cerr << "from get info fonction\n";
      //      for(int j = 0; j < num_bins_field;j++)
      //{
      //  cout << target_cell << " " << j << " " << one_field[j] << '\n';
      //}
	     
      // now we have zoomed on the specific field and can set the limit of field precisely
      get_limits_linear_field (num_bins_field,
			       one_field,
			       min_x_field,
			       peak_location,
			       max_x_field,
			       peak_field,
			       percent_threshold_field);


      // update the data on that field based on the zoomed-in approach
      // cerr << "Fields limit before zoom: " << low_field_limit[i] << " " << high_field_limit[i] << '\n';
      low_field_limit[i]=low_field_limit[i]+((high_field_limit[i]-low_field_limit[i])/num_bins_field)*min_x_field;
      high_field_limit[i]=low_field_limit[i]+((high_field_limit[i]-low_field_limit[i])/num_bins_field)*max_x_field; 
      peak_fr_field[i]=peak_field;
      field_peak_x[i]=low_field_limit[i]+((high_field_limit[i]-low_field_limit[i])/num_bins_field)*peak_location;
      // cerr << "Fields limit after zoom: " << low_field_limit[i] << " " << high_field_limit[i] << '\n';
    }
  delete[] x_whl_field;
  delete[] occ_map_field;
  delete[] all_fields;
  delete[] map_copy;
  return true;
}
bool make_field_firing_map_1d(string prog_name, double low_field_limit, double high_field_limit,double *x_whl, int whl_lines,double* map, int num_bins_field,int* res,int* clu, int res_lines, int target_cell, int res_samples_per_whl_sample,double ms_per_sample,int* start_interval,int* end_interval, int interval_lines)
{
  double* x_whl_field;
  double* x_spike;
  double* occ_map;
  int max_x = 100; // rescale the pixels in the map
  int pixels_per_bin_field = max_x/num_bins_field;
  x_whl_field = new double [whl_lines];
  x_spike = new double [res_lines];
  occ_map= new double[num_bins_field];
  //  cerr << "field limits: " << low_field_limit << " " << high_field_limit << '\n';
  // keep only field values and scale to 0-100
  for (int j = 0; j < whl_lines; j++)
    {
      if (x_whl[j]>low_field_limit&&x_whl[j]<high_field_limit)
	{x_whl_field[j]=(x_whl[j]-low_field_limit)/(high_field_limit-low_field_limit)*max_x;}
      else
	{ x_whl_field[j]=-1;}
    }
  //  cerr << "max in x_whl_field: " << find_max(whl_lines,x_whl_field) << "\n";
  
  // reset the spike position, to the new whl file value
  spike_position(prog_name,
		 x_whl_field,
		 whl_lines,
		 res,
		 res_lines,
		 x_spike,
		 res_samples_per_whl_sample,
		 start_interval,
		 end_interval,
		 interval_lines);
    // make an occupancy map in the field
  occupancy_histogram(num_bins_field, // num of bins x
		      pixels_per_bin_field,
		      x_whl_field, 
		      whl_lines, // num lines in whl data
		      occ_map, // occupancy map
		      ms_per_sample, // ms per sample for whl data
		      start_interval, // starts of the intervals in res value
		      end_interval, // ends of intervals in res value
		      interval_lines, // number of intervals
		      res_samples_per_whl_sample,
		      1); // because no repetition on the position axis

  // smooth occupancy map
  smooth_double_gaussian(prog_name,occ_map,num_bins_field,2,-1.0);

  //  cerr << "target cell: " << target_cell << "\n";
  create_place_field_linear(num_bins_field, pixels_per_bin_field, x_spike, clu, res_lines, target_cell, occ_map, map,1);
  
  /// smooth the field
  smooth_double_gaussian(prog_name,map, num_bins_field,2,-1.0);
  
  return true;
}



bool detect_one_field( double* histo,
		       int num_bins,
		       int min_num_bins_fields,
		       double threshold,
		       double set_edges_to_minus_one_until_hz, // if edge of field are above that, set to -1
		       int& min_x_field,
		       int& max_x_field,
		       int& peak_location,
		       double& peak_field,
		       double invalid)
{ // 1d
  // function to detect one field starting from the peak value
  // the pixels for which the function tries to cumulate to form a field are set to invalid
  // so that the function do not always work with the same pixels if called many times
  // also, the pixels bordering a fields that are above threshold are set to -1 to avoid 
  // detecting the border of a field as a field
  int max_index;
  double max;
  int num_positive_bins;
  int move;
  int move_backward;
  int move_forward;
  int move_edges=0;
  max=find_max(num_bins,histo,max_index);
  if(max<threshold)
    {  
      min_x_field=-1.0;
      max_x_field=-1.0;
      peak_location=-1.0;
      peak_field=-1.0;
    }
  else
    {
      move_forward=0;
      move_backward=0;
      num_positive_bins=0;
      histo[max_index]=-1.0;
      // start from max and go backward to add bins to the field
      move=max_index-1;
      while(move>=0 && histo[move]>threshold)
	{
	  histo[move]=-1.0;
	  num_positive_bins++;
	  move_backward++;
	  move--;
	}
      // remove possible edges
      move_edges=move;
      while(move_edges>=0 && histo[move]>set_edges_to_minus_one_until_hz)
	{
	  histo[move]=-1.0;
	  move_edges--;
	}
      // start from max and go forward to add bins to the field
      move=max_index+1;
      while(move<num_bins && histo[move]>threshold)
	{
	  histo[move]=-1.0;
	  num_positive_bins++;
	  move_forward++;
	  move++;
	}
      // remove possible edges
      move_edges=move;
      while(move_edges<num_bins&& histo[move]>set_edges_to_minus_one_until_hz)
	{
	  histo[move]=-1.0;
	  move_edges++;
	}
      if ( num_positive_bins >= min_num_bins_fields )
	{
	  min_x_field=max_index-move_backward;
	  max_x_field=max_index+move_forward;
	  peak_location=max_index;
	  peak_field=max;
	}
      else 
	{
	  min_x_field=-1.0;
	  max_x_field=-1.0;
	  peak_location=-1.0;
	  peak_field=-1.0;
	}
    }
  return 1;  
}

bool detect_one_field( double* map,
		       int x_bins,
		       int y_bins,
		       int min_num_bins_fields,
		       double threshold,
		       double& mean_x_field,
		       double& mean_y_field,
		       double& max_radius_field,
		       int& num_bins_field,
		       double invalid)
{
  //  one improvment would be to modify so that the edge of a field could be treated as a field if the firing rate is above threshold
  // that only occurs if a field has a firing rate above 25 Hz, which is rare for ca1
  // function to detect on field starting from the peak value
  // the pixels for which the function tries to cumulate to form a field are set to invalid
  // so that the function do not always work with the same pixels if called many times
  
  int* x_positive_pixels; // x value of the positive pixels
  int* y_positive_pixels; // y value of the positive pixels
  int num_positive_pixels=0; 
  int num_bins= x_bins*y_bins; // in the map
  int max_index; // index of the peak in the map
  double max; // peak value
  int x_max; // x value of the peak
  int y_max; // y value of the peak
  int margin; // when distance around the peak to add pixels
  int x_check;
  int y_check;
  int x_adj; // to find positive adjacent pixels
  int y_adj; 
  bool added; // flag to see if a pixel was added for a given margin
  bool* map_positive; // flag for pixels that have been added to field
  double possible_radius;
  map_positive = new bool [num_bins];
  x_positive_pixels = new int [num_bins];
  y_positive_pixels = new int [num_bins];
  for (int i = 0 ; i < num_bins; i++)
    {
      map_positive[i]=false;
    }
  // find the max value in the map
  max=find_max(num_bins,map,max_index);
  if(max<threshold)
    {  
      mean_x_field=-1.0;
      mean_y_field=-1.0;
      max_radius_field=-1.0;
    }
  else // get the field information
    { // add the pixel with the max
      num_positive_pixels=0;
      get_x_and_y_bin_from_index(x_bins,
				 y_bins,
				 max_index,
				 x_max,
				 y_max);
      x_positive_pixels[num_positive_pixels]= x_max;
      y_positive_pixels[num_positive_pixels]= y_max;
      map[max_index]= invalid;
      map_positive[max_index]=true;
      margin=0;
      added=true;
      // to be added a pixel needs to  1) be above threshold and
      // 2) contact with a positive pixel
      while (added==true)
	{
	  added=false;
	  margin++; // radius from the max firing rate pixel in field
	  //
	  // do the left vertical band
	  //
	  x_check=x_max-margin;
	  
	  if(x_check>=0)
	    {
	      for (y_check=y_max-margin;y_check <= y_max+margin; y_check++)
		{
		  if (y_check >=0 && y_check < y_bins) // if y within legal range
		    {
		      if (map[get_index_from_x_and_y_bin(x_bins,y_bins,x_check,y_check)] > threshold)
			{
			  // we found a pixel in the margin that is above threshold, now look 
			  // if adjacent pixels were set true in map_positive 
			  for (x_adj = x_check -1 ; x_adj <= x_check + 1 ;x_adj++)
			    {
			      if (x_adj>=0 && x_adj < x_bins)
				for (y_adj = y_check -1; y_adj <= y_check+1; y_adj++)
				  {
				    if (y_adj>=0 && y_adj < y_bins)
				      {
					if (map_positive[get_index_from_x_and_y_bin(x_bins,y_bins,x_adj,y_adj)] == true)
					  { // we found a pixel adjacent the pixel of interest that is positive
					    // set the current pixel positive
					    added=true;
					    map_positive[get_index_from_x_and_y_bin(x_bins,y_bins,x_check,y_check)]=true;
					    num_positive_pixels++;
					    x_positive_pixels[num_positive_pixels]=x_check;
					    y_positive_pixels[num_positive_pixels]=y_check;
					    map[get_index_from_x_and_y_bin(x_bins,
					    				   y_bins,
					    				   x_positive_pixels[num_positive_pixels],
					    				   y_positive_pixels[num_positive_pixels])]= invalid;
					    // two for loops because the pixel was already added ////
					    y_adj=y_check+1;
					    x_adj=x_check+1;
					  }
				      }
				  }
			    }
			}
		      
		    }
		}
	    }
	  //
	  // do the right vertical band
	  //
	  
	  x_check=x_max+margin;
	  if(x_check<x_bins)
	    {
	      for (y_check=y_max-margin;y_check <= y_max+margin; y_check++)
		{
		  if (y_check >=0 && y_check < y_bins)
		    {
		      if (map[get_index_from_x_and_y_bin(x_bins,y_bins,x_check,y_check)] > threshold)
			{
			  // we found a pixel in the margin that is above threshold, now look 
			  // if adjacent pixels were set true in map_positive 
			  for (x_adj = x_check -1 ; x_adj <= x_check + 1 ;x_adj++)
			    {
			      if (x_adj>=0 && x_adj < x_bins)
				for (y_adj = y_check -1; y_adj <= y_check+1; y_adj++)
				  {
				    if (y_adj>=0 && y_adj < y_bins)
				      {
					if (map_positive[get_index_from_x_and_y_bin(x_bins,y_bins,x_adj,y_adj)] == true)
					  { // we found a pixel adjacent the pixel of interest that is positive
					    // set the current pixel positive
					    added=true;
					    map_positive[get_index_from_x_and_y_bin(x_bins,y_bins,x_check,y_check)]=true;
					    num_positive_pixels++;
					    x_positive_pixels[num_positive_pixels]=x_check;
					    y_positive_pixels[num_positive_pixels]=y_check;
					    map[get_index_from_x_and_y_bin(x_bins,y_bins,x_positive_pixels[num_positive_pixels],y_positive_pixels[num_positive_pixels])]= invalid;
					    // should find a way to exit the two for loop to save time ////
					    y_adj=y_check+1;
					    x_adj=x_check+1;
					  }
				      }
				  }
			    }
			}
		      
		    }
		}
	    }
	  //
	  // do the top horizontal band
	  //
	  y_check=y_max+margin;
	  if(y_check<y_bins)
	    {
	      for (x_check=x_max-margin+1;x_check <= x_max+margin-1; x_check++) 
		{
		  if (x_check >=0 && x_check < x_bins)
		    {
		      if (map[get_index_from_x_and_y_bin(x_bins,y_bins,x_check,y_check)] > threshold)
			{
			  // we found a pixel in the margin that is above threshold, now look 
			  // if adjacent pixels were set true in map_positive 
			  for (x_adj = x_check -1 ; x_adj <= x_check + 1 ;x_adj++)
			    {
			      if (x_adj>=0 && x_adj < x_bins)
				for (y_adj = y_check -1; y_adj <= y_check+1; y_adj++)
				  {
				    if (y_adj>=0 && y_adj < y_bins)
				      {
					if (map_positive[get_index_from_x_and_y_bin(x_bins,y_bins,x_adj,y_adj)] == true)
					  { // we found a pixel adjacent the pixel of interest that is positive
					    // set the current pixel positive
					    added=true;
					    map_positive[get_index_from_x_and_y_bin(x_bins,y_bins,x_check,y_check)]=true;
					    num_positive_pixels++;
					    x_positive_pixels[num_positive_pixels]=x_check;
					    y_positive_pixels[num_positive_pixels]=y_check;
					    map[get_index_from_x_and_y_bin(x_bins,y_bins,x_positive_pixels[num_positive_pixels],y_positive_pixels[num_positive_pixels])]= invalid;
					    // should find a way to exit the two for loop to save time ////
					    y_adj=y_check+1;
					    x_adj=x_check+1;
					  }
				      }
				  }
			    }
			}
		      
		    }
		}
	    }

	  //
	  // do the bottom horizontal band
	  //
	  y_check=y_max-margin;
	  if(y_check>=0)
	    {
	      for (x_check=x_max-margin+1;x_check <= x_max+margin-1; x_check++) 
		{
		  if (x_check >=0 && x_check < x_bins)
		    {
		      if (map[get_index_from_x_and_y_bin(x_bins,y_bins,x_check,y_check)] > threshold)
			{
			  // we found a pixel in the margin that is above threshold, now look 
			  // if adjacent pixels were set true in map_positive 
			  for (x_adj = x_check -1 ; x_adj <= x_check + 1 ;x_adj++)
			    {
			      if (x_adj>=0 && x_adj < x_bins)
				for (y_adj = y_check -1; y_adj <= y_check+1; y_adj++)
				  {
				    if (y_adj>=0 && y_adj < y_bins)
				      {
					if (map_positive[get_index_from_x_and_y_bin(x_bins,y_bins,x_adj,y_adj)] == true)
					  { // we found a pixel adjacent the pixel of interest that is positive
					    // set the current pixel positive
					    added=true;
					    map_positive[get_index_from_x_and_y_bin(x_bins,y_bins,x_check,y_check)]=true;
					    num_positive_pixels++;
					    x_positive_pixels[num_positive_pixels]=x_check;
					    y_positive_pixels[num_positive_pixels]=y_check;
					    map[get_index_from_x_and_y_bin(x_bins,y_bins,x_positive_pixels[num_positive_pixels],y_positive_pixels[num_positive_pixels])]= invalid;
					    // should find a way to exit the two for loop to save time ////
					    y_adj=y_check+1;
					    x_adj=x_check+1;
					  }
				      }
				  }
			    }
			}
		      
		    }
		}
	    }
	    }
      // if enough pixels were detected to form a field, get the mean x and y 
      // and set the value to invalid in map
      if (num_positive_pixels >= min_num_bins_fields)
	{
	  num_bins_field=num_positive_pixels+1;// because it is not the index now
	  mean_x_field=0;
	  mean_y_field=0;
	  max_radius_field=0;
	  for (int i = 0; i < num_positive_pixels; i++)
	    {
	      mean_x_field=mean_x_field+x_positive_pixels[i];
	      mean_y_field=mean_y_field+y_positive_pixels[i];
	    }
	  mean_x_field=mean_x_field/num_positive_pixels;
	  mean_y_field=mean_y_field/num_positive_pixels;
	  for (int i = 0; i < num_positive_pixels; i++)
	    {
	      possible_radius=distance(mean_x_field,mean_y_field,x_positive_pixels[i],y_positive_pixels[i]);
	      if (possible_radius > max_radius_field)
		{
		  max_radius_field=possible_radius;
		}
	    }
	}
      else
	{

	  mean_x_field=-1;
	  mean_y_field=-1;
	  max_radius_field=-1.0;
	  num_bins_field=-1;
	}
    }
  delete [] y_positive_pixels;
  delete [] x_positive_pixels;
  delete [] map_positive;
  return 1;
}
bool detect_one_field( double* map,
		       int x_bins,
		       int y_bins,
		       int min_num_bins_fields,
		       double threshold,
		       double& mean_x_field,
		       double& mean_y_field,
		       double& max_radius_field,
		       int& num_bins_field,
		       double invalid,
		       double* field)
{
  // function to detect on field starting from the peak value
  // the pixels for which the function tries to cumulate to form a field are set to invalid
  // so that the function do not always work with the same pixels if called many times
  int index;
  int* x_positive_pixels; // x value of the positive pixels
  int* y_positive_pixels; // y value of the positive pixels
  int num_positive_pixels=0; 
  int num_bins= x_bins*y_bins; // in the map
  int max_index; // index of the peak in the map
  double max; // peak value
  int x_max; // x value of the peak
  int y_max; // y value of the peak
  int margin; // when distance around the peak to add pixels
  int x_check;
  int y_check;
  int x_adj; // to find positive adjacent pixels
  int y_adj; 
  bool added; // flag to see if a pixel was added for a given margin
  bool* map_positive; // flag for pixels that have been added to field
  double possible_radius;
  map_positive = new bool [num_bins];
  x_positive_pixels = new int [num_bins];
  y_positive_pixels = new int [num_bins];
  for (int i = 0 ; i < num_bins; i++)
    {
      map_positive[i]=false;
    }
  // set the field array to invalid
  set_array_to_value(field,num_bins,invalid);
  // find the max value in the map
  max=find_max(num_bins,map,max_index);
  if(max<threshold)
    {  
      mean_x_field=-1;
      mean_y_field=-1;
      max_radius_field=-1;
    }
  else
    { // loop from the max pixel and try to add as many positive pixels as possible
      num_positive_pixels=0;
      get_x_and_y_bin_from_index(x_bins,
				 y_bins,
				 max_index,
				 x_max,
				 y_max);
      x_positive_pixels[num_positive_pixels]= x_max;
      y_positive_pixels[num_positive_pixels]= y_max;
      field[max_index]=map[max_index];
      map[max_index]= invalid;
      map_positive[max_index]=true;
      margin=0;
      added=true;
      // to be added a pixel needs to  1) be above threshold and
      // 2) contact with a positive pixel
      while (added==true)
	{
	  added=false;
	  margin++;
	  //
	  // do the left vertical band
	  //
	  x_check=x_max-margin;
	  
	  if(x_check>=0)
	    {
	      for (y_check=y_max-margin;y_check <= y_max+margin; y_check++)
		{
		  if (y_check >=0 && y_check < y_bins) // if y within legal range
		    {
		      if (map[get_index_from_x_and_y_bin(x_bins,y_bins,x_check,y_check)] > threshold)
			{
			  // we found a pixel in the margin that is above threshold, now look 
			  // if adjacent pixels were set true in map_positive 
			  for (x_adj = x_check -1 ; x_adj <= x_check + 1 ;x_adj++)
			    {
			      if (x_adj>=0 && x_adj < x_bins)
				for (y_adj = y_check -1; y_adj <= y_check+1; y_adj++)
				  {
				    if (y_adj>=0 && y_adj < y_bins)
				      {
					if (map_positive[get_index_from_x_and_y_bin(x_bins,y_bins,x_adj,y_adj)] == true)
					  { // we found a pixel adjacent the pixel of interest that is positive
					    // set the current pixel positive
					    added=true;
					    map_positive[get_index_from_x_and_y_bin(x_bins,y_bins,x_check,y_check)]=true;
					    num_positive_pixels++;
					    x_positive_pixels[num_positive_pixels]=x_check;
					    y_positive_pixels[num_positive_pixels]=y_check;
					    index=get_index_from_x_and_y_bin(x_bins,
									     y_bins,
									     x_positive_pixels[num_positive_pixels],
									     y_positive_pixels[num_positive_pixels]);
					    field[index]=map[index];
					    map[index]= invalid;
					    // two for loops because the pixel was already added ////
					    y_adj=y_check+1;
					    x_adj=x_check+1;
					  }
				      }
				  }
			    }
			}
		      
		    }
		}
	    }
	  //
	  // do the right vertical band
	  //
	  
	  x_check=x_max+margin;
	  if(x_check<x_bins)
	    {
	      for (y_check=y_max-margin;y_check <= y_max+margin; y_check++)
		{
		  if (y_check >=0 && y_check < y_bins)
		    {
		      if (map[get_index_from_x_and_y_bin(x_bins,y_bins,x_check,y_check)] > threshold)
			{
			  // we found a pixel in the margin that is above threshold, now look 
			  // if adjacent pixels were set true in map_positive 
			  for (x_adj = x_check -1 ; x_adj <= x_check + 1 ;x_adj++)
			    {
			      if (x_adj>=0 && x_adj < x_bins)
				for (y_adj = y_check -1; y_adj <= y_check+1; y_adj++)
				  {
				    if (y_adj>=0 && y_adj < y_bins)
				      {
					if (map_positive[get_index_from_x_and_y_bin(x_bins,y_bins,x_adj,y_adj)] == true)
					  { // we found a pixel adjacent the pixel of interest that is positive
					    // set the current pixel positive
					    added=true;
					    map_positive[get_index_from_x_and_y_bin(x_bins,y_bins,x_check,y_check)]=true;
					    num_positive_pixels++;
					    x_positive_pixels[num_positive_pixels]=x_check;
					    y_positive_pixels[num_positive_pixels]=y_check;
					    index=get_index_from_x_and_y_bin(x_bins,
									     y_bins,
									     x_positive_pixels[num_positive_pixels],
									     y_positive_pixels[num_positive_pixels]);
					    field[index]=map[index];
					    map[index]= invalid;
					    // should find a way to exit the two for loop to save time ////
					    y_adj=y_check+1;
					    x_adj=x_check+1;
					  }
				      }
				  }
			    }
			}
		      
		    }
		}
	    }
	  //
	  // do the top horizontal band
	  //
	  y_check=y_max+margin;
	  if(y_check<y_bins)
	    {
	      for (x_check=x_max-margin+1;x_check <= x_max+margin-1; x_check++) 
		{
		  if (x_check >=0 && x_check < x_bins)
		    {
		      if (map[get_index_from_x_and_y_bin(x_bins,y_bins,x_check,y_check)] > threshold)
			{
			  // we found a pixel in the margin that is above threshold, now look 
			  // if adjacent pixels were set true in map_positive 
			  for (x_adj = x_check -1 ; x_adj <= x_check + 1 ;x_adj++)
			    {
			      if (x_adj>=0 && x_adj < x_bins)
				for (y_adj = y_check -1; y_adj <= y_check+1; y_adj++)
				  {
				    if (y_adj>=0 && y_adj < y_bins)
				      {
					if (map_positive[get_index_from_x_and_y_bin(x_bins,y_bins,x_adj,y_adj)] == true)
					  { // we found a pixel adjacent the pixel of interest that is positive
					    // set the current pixel positive
					    added=true;
					    map_positive[get_index_from_x_and_y_bin(x_bins,y_bins,x_check,y_check)]=true;
					    num_positive_pixels++;
					    x_positive_pixels[num_positive_pixels]=x_check;
					    y_positive_pixels[num_positive_pixels]=y_check;
					    index=get_index_from_x_and_y_bin(x_bins,
									     y_bins,
									     x_positive_pixels[num_positive_pixels],
									     y_positive_pixels[num_positive_pixels]);
					    field[index]=map[index];
					    map[index]= invalid;
					    // should find a way to exit the two for loop to save time ////
					    y_adj=y_check+1;
					    x_adj=x_check+1;
					  }
				      }
				  }
			    }
			}
		      
		    }
		}
	    }

	  //
	  // do the bottom horizontal band
	  //
	  y_check=y_max-margin;
	  if(y_check>=0)
	    {
	      for (x_check=x_max-margin+1;x_check <= x_max+margin-1; x_check++) 
		{
		  if (x_check >=0 && x_check < x_bins)
		    {
		      if (map[get_index_from_x_and_y_bin(x_bins,y_bins,x_check,y_check)] > threshold)
			{
			  // we found a pixel in the margin that is above threshold, now look 
			  // if adjacent pixels were set true in map_positive 
			  for (x_adj = x_check -1 ; x_adj <= x_check + 1 ;x_adj++)
			    {
			      if (x_adj>=0 && x_adj < x_bins)
				for (y_adj = y_check -1; y_adj <= y_check+1; y_adj++)
				  {
				    if (y_adj>=0 && y_adj < y_bins)
				      {
					if (map_positive[get_index_from_x_and_y_bin(x_bins,y_bins,x_adj,y_adj)] == true)
					  { // we found a pixel adjacent the pixel of interest that is positive
					    // set the current pixel positive
					    added=true;
					    map_positive[get_index_from_x_and_y_bin(x_bins,y_bins,x_check,y_check)]=true;
					    num_positive_pixels++;
					    x_positive_pixels[num_positive_pixels]=x_check;
					    y_positive_pixels[num_positive_pixels]=y_check;
					    index=get_index_from_x_and_y_bin(x_bins,
									     y_bins,
									     x_positive_pixels[num_positive_pixels],
									     y_positive_pixels[num_positive_pixels]);
					    field[index]=map[index];
					    map[index]= invalid;
					    // should find a way to exit the two for loop to save time ////
					    y_adj=y_check+1;
					    x_adj=x_check+1;
					  }
				      }
				  }
			    }
			}
		      
		    }
		}
	    }
	}
      // if enough pixels were detected to form a field, get the mean x and y 
      // and set the value to invalid in map
      if (num_positive_pixels >= min_num_bins_fields)
	{
	  num_bins_field=num_positive_pixels+1;// because it is not the index now
	  mean_x_field=0;
	  mean_y_field=0;
	  max_radius_field=0;
	  for (int i = 0; i < num_positive_pixels; i++)
	    {
	      mean_x_field=mean_x_field+x_positive_pixels[i];
	      mean_y_field=mean_y_field+y_positive_pixels[i];
	    }
	  mean_x_field=mean_x_field/num_positive_pixels;
	  mean_y_field=mean_y_field/num_positive_pixels;
	  for (int i = 0; i < num_positive_pixels; i++)
	    {
	      possible_radius=distance(mean_x_field,mean_y_field,x_positive_pixels[i],y_positive_pixels[i]);
	      if (possible_radius > max_radius_field)
		{
		  max_radius_field=possible_radius;
		}
	    }
	}
      else
	{

	  mean_x_field=-1;
	  mean_y_field=-1;
	  max_radius_field=-1;
	  num_bins_field=-1;
	}
    }
  delete [] y_positive_pixels;
  delete [] x_positive_pixels;
  delete [] map_positive;
  return 1;
}


double detect_and_remove_field(string program_name,
			       double *map,
			       int x_bins,
			       int y_bins,
			       int num_fields_to_detect,
			       int min_num_bins_fields,
			       float threshold,
			       double invalid)
{
  /********************************************************
      funtion to detect fields in a map and remove them
  **********************************************************/
  double* x_field;
  double* y_field;
  double* radius_field;
  int* num_bins_field;

  int index;
  x_field= new double[num_fields_to_detect];
  y_field= new double[num_fields_to_detect];
  radius_field= new double[num_fields_to_detect];
  num_bins_field= new int[num_fields_to_detect];

  for (int i = 0; i < num_fields_to_detect ; i++)
    {
      // that function set to invalid the fieldfield
      detect_one_field(map,
		       x_bins,
		       y_bins,
		       min_num_bins_fields,
		       threshold,
		       x_field[i],
		       y_field[i],
		       radius_field[i],
		       num_bins_field[i],
		       invalid);
    }
  for (int i = 0; i < num_fields_to_detect ; i++)
    {
      if (x_field[i] != -1 && y_field[i] != -1)
	{
	  // set the mean of the field to 1 in the map
	  index=get_index_from_x_and_y_bin(x_bins,y_bins,(int)x_field[i],(int)y_field[i]);
	  map[index]=1;
	}
    }
  delete[] x_field;
  delete[] y_field;
  delete[] radius_field;
  return 0;
}


bool grid_closest_peaks_to_middle(string prog_name,
				  double *map,
				  int x_bins,
				  int y_bins,
				  double pixels_per_bin,
				  int num_fields_to_detect,
				  int min_num_bins_fields,
				  float threshold,
				  double invalid,
				  double* x_field_res, // res for results
				  double* y_field_res,
				  double* radius_field_res,
				  double* distance_to_mid_res,
				  int* area_field_res,
				  int num_fields_in_res)
{
  /***********************************************************************
      detect the closest peaks to the middle of the map (include field
      at center)
  ************************************************************************/
  double* x_field;
  double* y_field;
  double* distance_to_mid;
  double* radius_field;
  int* area_field;
  int index=0;
  int num_valid_fields=0;
  int mid_x=x_bins/2;
  int mid_y=y_bins/2;

  x_field = new double [num_fields_to_detect];
  y_field = new double [num_fields_to_detect];
  distance_to_mid = new double [num_fields_to_detect];
  radius_field = new double [num_fields_to_detect];
  area_field = new int [num_fields_to_detect];
  // detect the fields
  for(int i = 0; i < num_fields_to_detect ; i++)
    { 
      detect_one_field(map,
		       x_bins,
		       y_bins,
		       min_num_bins_fields,
		       threshold,
		       x_field[i],
		       y_field[i],
		       radius_field[i],
		       area_field[i],
		       invalid);
      if(x_field[i]!=-1)
	{num_valid_fields++;}
    }
 
  set_array_to_value(x_field_res,num_fields_in_res,-1);
  set_array_to_value(y_field_res,num_fields_in_res,-1);
  set_array_to_value(radius_field_res,num_fields_in_res,-1);
  set_array_to_value(distance_to_mid_res,num_fields_in_res,-1);
  set_array_to_value(area_field_res,num_fields_in_res,-1);
  
  // get the distance between each field and center
  for(int i = 0; i < num_fields_to_detect ; i++)
    {
      if (x_field[i] != -1 && y_field[i] != -1)
	{
	  distance_to_mid[i]=distance(mid_x,mid_y,x_field[i],y_field[i]);
	}
      else
	{
	  distance_to_mid[i]=-1;
	}
    }
  // get the position of the fields closer to the center of the map
  for (int i = 0; i < num_fields_in_res && i < num_valid_fields; i++)
    {
      distance_to_mid_res[i]=999999999; // should be larger what is in the data
      for(int j = 0; j < num_fields_to_detect ; j++)
	{
	  if (distance_to_mid[j]!=-1)
	    {
	      if (distance_to_mid[j]<distance_to_mid_res[i])
		{
		  index=j;
		  // save the data for the results
		  distance_to_mid_res[i]=distance_to_mid[j];
		}
	    }
	}
      // save the results and set the smallest distance to -1
      x_field_res[i]=x_field[index]*pixels_per_bin;
      y_field_res[i]=y_field[index]*pixels_per_bin;
      radius_field_res[i]=radius_field[index]*pixels_per_bin;
      area_field_res[i]=area_field[index]*pixels_per_bin;
      distance_to_mid_res[i]=distance_to_mid_res[i]*pixels_per_bin;
      distance_to_mid[index]=-1;
    }
  delete[] x_field;
  delete[] y_field;
  delete[] radius_field;
  delete[] distance_to_mid;
  delete[] area_field;
  return true;
}


double grid_spacing(string prog_name,
		    double *map,
		    int x_bins,
		    int y_bins,
		    double pixels_per_bin,
		    int num_fields_to_detect,
		    int min_num_bins_fields,
		    float threshold,
		    double invalid)
{
  /********************************************************
      funtion to detect fields in a map and remove them
  **********************************************************/
  
  double* x_field;
  double* y_field;
  double* radius;
  double* distance_to_mid;
  int* area_field;
  double mean_distance_to_mid =0;
  int num_fields = 7;
  int valid_fields=0;
  x_field = new double [num_fields];
  y_field = new double [num_fields];
  radius = new double [num_fields];
  distance_to_mid = new double [num_fields];
  area_field = new int [num_fields];
  grid_closest_peaks_to_middle(prog_name,
			       map,
			       x_bins,
			       y_bins,
			       pixels_per_bin,
			       num_fields_to_detect,
			       min_num_bins_fields,
			       threshold,
			       invalid,
			       x_field, // res for results
			       y_field,
			       radius,
			       distance_to_mid,
			       area_field,
			       num_fields);
  
  for (int i = 1; i < num_fields; i++) // start to 1 to eliminate the field at center
    {
      if (distance_to_mid[i] != -1)
	{
	  mean_distance_to_mid=mean_distance_to_mid+distance_to_mid[i];
	  valid_fields++;
	}
    }
  
  delete[] x_field;
  delete[] y_field;
  delete[] radius;
  delete[] distance_to_mid;
  delete[] area_field;
  return mean_distance_to_mid/valid_fields;
}

void grid_ellipse(string prog_name, 
		  double *map, 
		  int x_bins, 
		  int y_bins, 
		  double pixels_per_bin, 
		  int num_fields_to_detect, 
		  int min_num_bins_fields, 
		  float threshold,
		  double invalid, 
		  double& a, 
		  double& b, 
		  double& ellipse_tilt_direction, 
		  double& ellipticity, 
		  double& eccentricity)
{
  /********************************************************
      funtion to detect fields in a map and remove them
  **********************************************************/
    double* x_field;
  double* y_field;
  double* radius;
  double* distance_to_mid;
  int* area_field;
  double* orientation;
  int num_fields = 7;
  int mid_x=(int)(x_bins*pixels_per_bin/2);
  int mid_y=(int)(y_bins*pixels_per_bin/2);
  
  double rotation; // in radians
  double aa; // semi-major for looping
  double bb; // semi-minor for looping
  double ss; // sum square of points to ellipse
  double aa_min, bb_min, rotation_min, ss_min;
  ss_min=-1.0;

  x_field = new double [num_fields];
  y_field = new double [num_fields];
  radius = new double [num_fields];
  distance_to_mid = new double [num_fields];
  area_field = new int [num_fields];
  orientation = new double [num_fields];
  grid_closest_peaks_to_middle(prog_name,
			       map,
			       x_bins,
			       y_bins,
			       pixels_per_bin,
			       num_fields_to_detect,
			       min_num_bins_fields,
			       threshold,
			       invalid,
			       x_field, // res for results
			       y_field,
			       radius,
			       distance_to_mid,
			       area_field,
			       num_fields);


  // get rid of the first field (at center of the autocorrelation)
  // move the fields so that the center is 0,0
  for (int i = 1; i < num_fields; i++) // start at one to eliminate the center of map
    { 
      x_field[i-1] = x_field[i]-mid_x;
      y_field[i-1] = y_field[i]-mid_y;
    }
  num_fields--;

  if(num_fields<6) // we have fewer than 6 peaks, don't calcluate ellipse-related scores
    {
      a = -1.0;
      b = -1.0;
      ellipse_tilt_direction = -1.0;
      ellipticity = -1.0;
      eccentricity = -1.0;
      return;
    }

  
  // now find the best fitting ellipse (smallest sum square of distance to ellips of the peaks) by changing rotation, aa and bb
  for(rotation = 0 ; rotation < M_PI; rotation = rotation+M_PI/72) // steps of 2.5 degrees 
    for(aa = 1; aa < mid_x; aa=aa+5) // from 1 pixel to half the size of the map by steps of 5 pixels
	for(bb = 1; bb < aa; bb=bb+5)
	  {
	    ss = ss_distance_points_ellipse(x_field,y_field,6,aa,bb,rotation);
	    if(ss_min==-1.0)
	      {
		aa_min=aa;
		bb_min=bb;
		rotation_min=rotation;
		ss_min = ss;
	      }
	    if(ss<ss_min)
	      {
		aa_min=aa;
		bb_min=bb;
		rotation_min=rotation;
		ss_min = ss;
	      }
	  }
	  
  a=aa_min; 
  b=bb_min; 
  ellipse_tilt_direction=rotation_min; 
  ellipticity = a/b;
  eccentricity = sqrt(1- ((b/a)*(b/a)) );



  delete[] x_field;
  delete[] y_field;
  delete[] radius;
  delete[] distance_to_mid;
  delete[] area_field;
  delete[] orientation;
  return;
}


double grid_orientation(string prog_name,
			double *map,
			int x_bins,
			int y_bins,
			double pixels_per_bin,
			int num_fields_to_detect,
			int min_num_bins_fields,
			float threshold,
			double invalid)
{
  /********************************************************
      funtion to detect fields in a map and remove them
  **********************************************************/
  double* x_field;
  double* y_field;
  double* radius;
  double* distance_to_mid;
  int* area_field;
  double* orientation;
  int num_fields = 7;
  double smallest_orientation=0;
  int mid_x=(int)(x_bins*pixels_per_bin/2);
  int mid_y=(int)(y_bins*pixels_per_bin/2);
  
  x_field = new double [num_fields];
  y_field = new double [num_fields];
  radius = new double [num_fields];
  distance_to_mid = new double [num_fields];
  area_field = new int [num_fields];
  orientation = new double [num_fields];
  grid_closest_peaks_to_middle(prog_name,
			       map,
			       x_bins,
			       y_bins,
			       pixels_per_bin,
			       num_fields_to_detect,
			       min_num_bins_fields,
			       threshold,
			       invalid,
			       x_field, // res for results
			       y_field,
			       radius,
			       distance_to_mid,
			       area_field,
			       num_fields);

  // we now calculate the angle between center of the map and each field
  smallest_orientation=360;
  for (int i = 1; i < num_fields; i++) // start at one to eliminate the center of map
    {
      if (x_field[i]!=-1)
	{
	  // now we need to get the angle for the 
	  orientation[i]=hux_heading(x_field[i]-mid_x,y_field[i]-mid_y);
	  if (orientation[i]<smallest_orientation)
	    {
	      smallest_orientation=orientation[i];
	    }
	}
    }
  delete[] x_field;
  delete[] y_field;
  delete[] radius;
  delete[] distance_to_mid;
  delete[] area_field;
  delete[] orientation;
  return smallest_orientation;
}

bool grid_correlation_rotation(string prog_name,
			       int target_cell,
			       double* one_auto_map,
			       int auto_num_bins_x,
			       int auto_num_bins_y,
			       double pixels_per_bin,
			       int number_fields_to_detect, // min number of bins in fields
			       int min_num_bins_per_field,
			       double field_threshold, 
			       int rotation_degrees,
			       double invalid)
{
  // function to calculate the correlation between the real autocorrelation
  // and the same rotated autocorrelation
  int num_fields = 7;
  int num_bins = auto_num_bins_x*auto_num_bins_y;
  double* original_map;
  double* rotated_map;
  double* x_field;
  double* y_field;
  double* radius;
  double* distance_to_mid;
  int* area_field;
  int mid_x=auto_num_bins_x/2;
  int mid_y=auto_num_bins_y/2;
  int x;
  int y;
  int d;
  int num_rotations=180/rotation_degrees;
  double min_radius; // for the ring
  double max_radius; // for the ring
  original_map = new double [num_bins];
  rotated_map = new double [num_bins];
  x_field = new double [num_fields];
  y_field = new double [num_fields];
  radius = new double [num_fields];
  distance_to_mid = new double [num_fields];
  area_field = new int [num_fields];
  // copy the original map before detection of fields
  for (int i = 0 ; i < num_bins ; i++)
    {
      original_map[i] = one_auto_map [i];
    }
  // get the position of the 6 fields close to mid of map
  grid_closest_peaks_to_middle(prog_name,
			       one_auto_map,
			       auto_num_bins_x,
			       auto_num_bins_y,
			       pixels_per_bin,
			       number_fields_to_detect,
			       min_num_bins_per_field,
			       field_threshold,
			       invalid,
			       x_field, // res for results
			       y_field,
			       radius,
			       distance_to_mid,
			       area_field,
			       num_fields);
  
  // to make the ring that will be rotated
  min_radius=radius[0]/pixels_per_bin; 
  if (min_radius >= auto_num_bins_x/4 || min_radius >= auto_num_bins_y/4)
    {
      cerr << prog_name << " function grid_correlation_rotation\n"
	   << "radius of central field was as big as the map\n"
	   << "set to half\n";
      min_radius=min_radius/2;
    }
  max_radius=0;
  for (int i = 1 ; i < num_fields; i++)
    {
      if (x_field[i] != -1)
	{
	  if ((distance_to_mid[i]+radius[i])/pixels_per_bin > max_radius)
	    {
	      max_radius=(distance_to_mid[i]+radius[i])/pixels_per_bin;
	    }
	}
    }
  // set the value outside the ring to invalid
  for (int i = 0 ; i < num_bins ; i++)
    {
      if (original_map[i] != invalid)
	{
	  // check the distance between that bin and the center of the map
	  get_x_and_y_bin_from_index(auto_num_bins_x,
				     auto_num_bins_y,
				     i,
				     x,
				     y);
	  d=(int)distance(mid_x,mid_y,x,y);
	  if (d<min_radius|| d>max_radius)
	    {
	      original_map[i] = invalid;
	    }
	}
    }
  
    // now we have just the ring containing the six fields around the center
  // of the autocorrelation map
  for (int i =0; i < num_rotations; i++)
    {
      for (int j = 0; j < num_bins; j++)
	{
	  rotated_map[j]=original_map[j];
	}
      
      map_rotate(prog_name,
		 rotated_map,
		 auto_num_bins_x,
		 auto_num_bins_y,
		 rotation_degrees*i,
		 invalid);
      
      cout << target_cell << " " << rotation_degrees*i << " " << correlation (prog_name,original_map,rotated_map,num_bins,invalid) << '\n';
    }
  delete[] original_map;
  delete[] rotated_map;
  delete[] x_field;
  delete[] y_field;
  delete[] radius;
  delete[] distance_to_mid;
  delete[] area_field;
  return true;
}
bool print_rotated_maps_for_correlation(string prog_name,
					int target_cell,
					double* one_auto_map,
					int auto_num_bins_x,
					int auto_num_bins_y,
					double pixels_per_bin,
					int number_fields_to_detect, // min number of bins in fields
					int min_num_bins_per_field,
					double field_threshold, 
					int rotation_degrees,
					double invalid)
{
  // print all the rotated maps that would be used to do gridness score
  int num_fields = 7;
  int num_bins = auto_num_bins_x*auto_num_bins_y;
  double* original_map;
  double* rotated_map;
  double* x_field;
  double* y_field;
  double* radius;
  double* distance_to_mid;
  int* area_field;
  int mid_x=auto_num_bins_x/2;
  int mid_y=auto_num_bins_y/2;
  int x;
  int y;
  int d;
  int num_rotations=180/rotation_degrees;
  double min_radius; // for the ring
  double max_radius; // for the ring
  original_map = new double [num_bins];
  rotated_map = new double [num_bins];
  x_field = new double [num_fields];
  y_field = new double [num_fields];
  radius = new double [num_fields];
  distance_to_mid = new double [num_fields];
  area_field = new int [num_fields];
  // copy the original map before detection of fields
  for (int i = 0 ; i < num_bins ; i++)
    {
      original_map[i] = one_auto_map [i];
    }
  // get the position of the 6 fields close to mid of map
  grid_closest_peaks_to_middle(prog_name,
			       one_auto_map,
			       auto_num_bins_x,
			       auto_num_bins_y,
			       pixels_per_bin,
			       number_fields_to_detect,
			       min_num_bins_per_field,
			       field_threshold,
			       invalid,
			       x_field, // res for results
			       y_field,
			       radius,
			       distance_to_mid,
			       area_field,
			       num_fields);
  
  // to make the ring that will be rotated
  min_radius=radius[0]/pixels_per_bin; 
  if (min_radius >= auto_num_bins_x/4 || min_radius >= auto_num_bins_y/4)
    {
      cerr << prog_name << " function print_rotated_maps_for_correlation\n"
	   << "radius of central field was as big as the map\n"
	   << "set to half\n";
      min_radius=min_radius/2;
    }
  max_radius=0;
  for (int i = 1 ; i < num_fields; i++)
    {  
      if (x_field[i] != -1)
	{
	  if ((distance_to_mid[i]+radius[i])/pixels_per_bin > max_radius)
	    {
	      max_radius=(distance_to_mid[i]+radius[i])/pixels_per_bin;
	    }
	}
    }
  // set the value outside the ring to invalid
  for (int i = 0 ; i < num_bins ; i++)
    {
      if (original_map[i] != invalid)
	{
	  // check the distance between that bin and the center of the map
	  get_x_and_y_bin_from_index(auto_num_bins_x,
				     auto_num_bins_y,
				     i,
				     x,
				     y);
	  d=(int)distance(mid_x,mid_y,x,y);
	  if (d<min_radius|| d>max_radius)
	    {
	      original_map[i] = invalid;
	    }
	}
    }
  
    // now we have just the ring containing the six fields around the center
  // of the autocorrelation map
  for (int i =0; i < num_rotations; i++)
    {
      for (int j = 0; j < num_bins; j++)
	{
	  rotated_map[j]=original_map[j];
	}
      
      map_rotate(prog_name,
		 rotated_map,
		 auto_num_bins_x,
		 auto_num_bins_y,
		 rotation_degrees*i,
		 invalid);
      

      for(int x = 0; x < auto_num_bins_x; x++)
	{
	  for(int y = 0; y < auto_num_bins_y; y++)
	    {
	      cout << target_cell << "00" << rotation_degrees*i << " "
		   << x << ' ' 
		   << y << ' ' 
		   << rotated_map[((x*auto_num_bins_y) + y)] << '\n'; 
	    }
	}
    }
  delete[] original_map;
  delete[] rotated_map;
  delete[] x_field;
  delete[] y_field;
  delete[] radius;
  delete[] distance_to_mid;
  delete[] area_field;
  return true;
}

double gridness_score(string prog_name,
		      double* one_auto_map,
		      int auto_num_bins_x,
		      int auto_num_bins_y,
		      double pixels_per_bin,
		      int number_fields_to_detect, // min number of bins in fields
		      int min_num_bins_per_field,
		      double field_threshold, 
		      int rotation_degrees,
		      double invalid)
{
  // function to calculate the gridness score
  int num_fields = 7;
  int num_valid_fields;
  int num_bins = auto_num_bins_x*auto_num_bins_y;
  double* original_map;
  double* rotated_map;
  double* x_field;
  double* y_field;
  double* radius;
  double* distance_to_mid;
  int* area_field;
  int mid_x=auto_num_bins_x/2;
  int mid_y=auto_num_bins_y/2;
  int x;
  int y;
  int d;
  double min_radius; // for the ring
  double max_radius; // for the ring
  double corr_30;
  double corr_60;
  double corr_90;
  double corr_120;
  double corr_150;
  original_map = new double [num_bins];
  rotated_map = new double [num_bins];
  x_field = new double [num_fields];
  y_field = new double [num_fields];
  radius = new double [num_fields];
  distance_to_mid = new double [num_fields];
  area_field = new int [num_fields];
  // copy the original map before detection of fields
  for (int i = 0 ; i < num_bins ; i++)
    {
      original_map[i] = one_auto_map [i];
    }
  // get the position of the 6 fields close to mid of map
  grid_closest_peaks_to_middle(prog_name,
			       one_auto_map,
			       auto_num_bins_x,
			       auto_num_bins_y,
			       pixels_per_bin,
			       number_fields_to_detect,
			       min_num_bins_per_field,
			       field_threshold,
			       invalid,
			       x_field, // res for results
			       y_field,
			       radius,
			       distance_to_mid,
			       area_field,
			       num_fields);
  
  num_valid_fields=0;
  for(int i =0; i < num_fields; i++)
    {
      if(x_field[i]!=-1)
	{
	  num_valid_fields++;
	}
    }

  // to make the ring that will be rotated
  min_radius=radius[0]/pixels_per_bin; 
  if (min_radius >= auto_num_bins_x/4 || min_radius >= auto_num_bins_y/4) // this check needs to be relative to the largest distance of valid bin from center... see below.
    {
      min_radius=min_radius/2;
    }
  max_radius=0;
  for (int i = 1 ; i < num_fields; i++)
    {
      if (x_field[i] != -1)
	{
	  if ((distance_to_mid[i]+radius[i])/pixels_per_bin > max_radius)
	    {
	      max_radius=(distance_to_mid[i]+radius[i])/pixels_per_bin;
	    }
	}
    }

  if(max_radius==0)
    {
      max_radius=auto_num_bins_x/4;
    }
  
  if(max_radius<=min_radius)
    {
      cerr << "max_radius: " << max_radius << " min_radius: " << min_radius <<", min_radius adjusted to " << max_radius/2 << '\n';
      min_radius=max_radius/2;
    }

  // set the value outside the ring to invalid
  for (int i = 0 ; i < num_bins ; i++)
    {
      if (original_map[i] != invalid)
	{
	  // check the distance between that bin and the center of the map
	  get_x_and_y_bin_from_index(auto_num_bins_x,
				     auto_num_bins_y,
				     i,
				     x,
				     y);
	  d=(int)distance(mid_x,mid_y,x,y);
	  if (d<min_radius|| d>max_radius)
	    {
	      original_map[i] = invalid;
	    }
	}
    }
  
  // do the 5 correlations for the gridness score
  for (int j = 0; j < num_bins; j++)
    {
      rotated_map[j]=original_map[j];
    }
  map_rotate(prog_name,
	     rotated_map,
	     auto_num_bins_x,
	     auto_num_bins_y,
	     30,
	     invalid);
  corr_30=correlation (prog_name,original_map,rotated_map,num_bins,invalid);
  for (int j = 0; j < num_bins; j++)
    {
      rotated_map[j]=original_map[j];
    }
  map_rotate(prog_name,
	     rotated_map,
	     auto_num_bins_x,
	     auto_num_bins_y,
	     60,
	     invalid);
  corr_60=correlation (prog_name,original_map,rotated_map,num_bins,invalid);
  for (int j = 0; j < num_bins; j++)
    {
      rotated_map[j]=original_map[j];
    }
  map_rotate(prog_name,
	     rotated_map,
	     auto_num_bins_x,
	     auto_num_bins_y,
	     90,
	     invalid);
  corr_90=correlation (prog_name,original_map,rotated_map,num_bins,invalid);
  for (int j = 0; j < num_bins; j++)
    {
      rotated_map[j]=original_map[j];
    }
  map_rotate(prog_name,
	     rotated_map,
	     auto_num_bins_x,
	     auto_num_bins_y,
	     120,
	     invalid);
  corr_120=correlation (prog_name,original_map,rotated_map,num_bins,invalid);
  for (int j = 0; j < num_bins; j++)
    {
      rotated_map[j]=original_map[j];
    }
  map_rotate(prog_name,
	     rotated_map,
	     auto_num_bins_x,
	     auto_num_bins_y,
	     150,
	     invalid);
  corr_150=correlation (prog_name,original_map,rotated_map,num_bins,invalid);
  
  delete[] original_map;
  delete[] rotated_map;
  delete[] x_field;
  delete[] y_field;
  delete[] radius;
  delete[] distance_to_mid;
  delete[] area_field;
  return ((corr_60+corr_120)/2) - ((corr_30+corr_90+corr_150)/3);
}
double gridness_score_all_place_map(string prog_name,
				    double* one_place_map,
				    int num_bins_x,
				    int num_bins_y,
				    double invalid)
{
  // function to calculate the gridness score
  int num_bins = num_bins_x*num_bins_y;
  double* rotated_map;
  double corr_30;
  double corr_60;
  double corr_90;
  double corr_120;
  double corr_150;
  rotated_map = new double [num_bins];
  
  // do the 5 correlations for the gridness score
  for (int j = 0; j < num_bins; j++)
    {
      rotated_map[j]=one_place_map[j];
    }
  map_rotate(prog_name,
	     rotated_map,
	     num_bins_x,
	     num_bins_y,
	     30,
	     invalid);
  corr_30=correlation (prog_name,one_place_map,rotated_map,num_bins,invalid);
  for (int j = 0; j < num_bins; j++)
    {
      rotated_map[j]=one_place_map[j];
    }
  map_rotate(prog_name,
	     rotated_map,
	     num_bins_x,
	     num_bins_y,
	     60,
	     invalid);
  corr_60=correlation (prog_name,one_place_map,rotated_map,num_bins,invalid);
  for (int j = 0; j < num_bins; j++)
    {
      rotated_map[j]=one_place_map[j];
    }
  map_rotate(prog_name,
	     rotated_map,
	     num_bins_x,
	     num_bins_y,
	     90,
	     invalid);
  corr_90=correlation (prog_name,one_place_map,rotated_map,num_bins,invalid);
  for (int j = 0; j < num_bins; j++)
    {
      rotated_map[j]=one_place_map[j];
    }
  map_rotate(prog_name,
	     rotated_map,
	     num_bins_x,
	     num_bins_y,
	     120,
	     invalid);
  corr_120=correlation (prog_name,one_place_map,rotated_map,num_bins,invalid);
  for (int j = 0; j < num_bins; j++)
    {
      rotated_map[j]=one_place_map[j];
    }
  map_rotate(prog_name,
	     rotated_map,
	     num_bins_x,
	     num_bins_y,
	     150,
	     invalid);
  corr_150=correlation (prog_name,one_place_map,rotated_map,num_bins,invalid);
  
  delete[] rotated_map;
  return ((corr_60+corr_120)/2) - ((corr_30+corr_90+corr_150)/3);
}







bool print_map_for_gridness(string prog_name,
			    int target_cell,
			    double* one_auto_map,
			    int auto_num_bins_x,
			    int auto_num_bins_y,
			    double pixels_per_bin,
			    int number_fields_to_detect, // min number of bins in fields
			    int min_num_bins_per_field,
			    double field_threshold, 
			    double invalid)
{
  // function to print the  autocorrelation that is used for gridness score
  int num_fields = 7;
  int num_bins = auto_num_bins_x*auto_num_bins_y;
  double* original_map;
  double* x_field;
  double* y_field;
  double* radius;
  double* distance_to_mid;
  int* area_field;
  int mid_x=auto_num_bins_x/2;
  int mid_y=auto_num_bins_y/2;
  int x;
  int y;
  int d;
  double min_radius; // for the ring
  double max_radius; // for the ring
  original_map = new double [num_bins];
  x_field = new double [num_fields];
  y_field = new double [num_fields];
  radius = new double [num_fields];
  distance_to_mid = new double [num_fields];
  area_field = new int [num_fields];
  // copy the original map before detection of fields
  for (int i = 0 ; i < num_bins ; i++)
    {
      original_map[i] = one_auto_map [i];
    }
  // get the position of the 6 fields close to mid of map
  grid_closest_peaks_to_middle(prog_name,
			       one_auto_map,
			       auto_num_bins_x,
			       auto_num_bins_y,
			       pixels_per_bin,
			       number_fields_to_detect,
			       min_num_bins_per_field,
			       field_threshold,
			       invalid,
			       x_field, // res for results
			       y_field,
			       radius,
			       distance_to_mid,
			       area_field,
			       num_fields);
  
  // to make the ring that will be rotated
  min_radius=radius[0]/pixels_per_bin; // maximum value would be a radius of 1/4
  if (min_radius >= auto_num_bins_x/4 || min_radius >= auto_num_bins_y/4)
    {
      min_radius=min_radius/2;
    }
  
  max_radius=0;
  for (int i = 1 ; i < num_fields; i++)
    {
      if (x_field[i] != -1)
	{
	  if ((distance_to_mid[i]+radius[i])/pixels_per_bin > max_radius)
	    {
	      max_radius=(distance_to_mid[i]+radius[i])/pixels_per_bin;
	    }
	}
    }
  // set the value outside the ring to invalid
  for (int i = 0 ; i < num_bins ; i++)
    {
      if (original_map[i] != invalid)
	{
	  // check the distance between that bin and the center of the map
	  get_x_and_y_bin_from_index(auto_num_bins_x,
				     auto_num_bins_y,
				     i,
				     x,
				     y);
	  d=(int)distance(mid_x,mid_y,x,y);
	  if (d<min_radius|| d>max_radius)
	    {
	      original_map[i] = invalid;
	    }
	}
    }
  
  for(int x = 0; x < auto_num_bins_x; x++)
    {
      for(int y = 0; y < auto_num_bins_y; y++)
	{
	  cout << target_cell << ' '
	       << x << ' ' 
	       << y << ' ' 
	       << original_map[((x*auto_num_bins_y) + y)] << '\n'; 
	}
    }
  delete[] original_map;
  delete[] x_field;
  delete[] y_field;
  delete[] radius;
  delete[] distance_to_mid;
  delete[] area_field;
  return true;
}
double information_score(string prog_name,
			 double* fr_map,
			 double* occ_map,
			 int map_size)
{
  
  /////////calculation for information score ////////////////
  /// see Skaggs et al. 1996, hippocampus
  double information_score=0;
  double total_occupancy=0;
  double* occupancy_probability;
  double info_j;
  double info_h;
  double global_fr;
  occupancy_probability = new double[map_size];
  // sum occupancy map to create occupancy probability
  for (int i = 0; i < map_size; i++)
    {
      if (occ_map[i]!=-1.0)
	{
	  total_occupancy += occ_map[i];
	} 
    }
  for (int i = 0; i < map_size; i++)
    {
      if (occ_map[i] != -1.0)
	{
	  occupancy_probability[i] = occ_map[i]/ total_occupancy;
  	} 
    }
  // calculate mean firing rate 
  global_fr=0;
  int valid = 0;
  for (int i = 0; i < map_size; i++)
    {
      if (occ_map[i] != -1.0)
	{
	  valid++;
	  global_fr+=fr_map[i]*occupancy_probability[i];
	}
    }

  // information score formula
  for (int i = 0; i < map_size; i++)
    {
      if(occ_map[i] != -1.0 && fr_map[i] !=-1.0)
	{
	  if (fr_map[i] == 0)
	    {
	      info_j = 0; 
	      info_h = 0;
	    }
	  else
	    { 
	      info_j = occupancy_probability[i]*fr_map[i]/global_fr;
	      info_h = log2(fr_map[i]/global_fr);
	    }
	  information_score += info_j*info_h;
	}
    }
  delete[] occupancy_probability;
  return information_score;
}



/*************************************************
 for debugging only !!
*************************************************/
double david_information_score(string prog_name,
			       double* fr_map,
			       double* occ_map,
			       int map_size)
{
  
  /////////calculation for information score ////////////////
  /// see Skaggs et al. 1996, hippocampus
  double information_score=0;
  double total_occupancy=0;
  double* occupancy_probability;
  double info_j;
  double info_h;
  double global_fr;
  double n;
  occupancy_probability = new double[map_size];
  // sum occupancy map to create occupancy probability
  for (int i = 0; i < map_size; i++)
    {
      if (occ_map[i]!=-1.0)
    {
      total_occupancy += occ_map[i];
    }
    }
  for (int i = 0; i < map_size; i++)
    {
      if (occ_map[i] != -1.0)
    {
      occupancy_probability[i] = occ_map[i]/ total_occupancy;
      }
    }
  // calculate mean firing rate
  global_fr=n=0;
  for (int i = 0; i < map_size; i++)
    {
      if (occ_map[i] != -1.0)
	{
	  n+=1;
	  global_fr+=fr_map[i];
	}
    }
  global_fr=global_fr/n;  // for some reason if I only do this instead of *occupancy then my score is reversed!!!!

  // information score formula
  for (int i = 0; i < map_size; i++)
    {
      if(occ_map[i] != -1.0 && fr_map[i] !=-1.0)
    {
      if (fr_map[i] == 0)
        {
          info_j = 0;
          info_h = 0;
        }
      else
        {
          info_j = occupancy_probability[i]*fr_map[i]/global_fr;
          info_h = log2(fr_map[i]/global_fr);
        }
      information_score += info_j*info_h;
    }
    }
  delete[] occupancy_probability;
  return information_score;
}
/*************************************************
 end of debugging only !!
*************************************************/


double spatial_coherence(string prog_name, double* fr_map, int num_x_bins, int num_y_bins,double invalid)
{ // based on Bonnevie et al 2013
  // correlation using a bin and the 8 bins surrounding the actual bin
  double* m2 = new double[num_x_bins*num_y_bins]; // map with the mean fo 8 surrounding bins
  int surround_valid;
  double sum;
  double r;
  
  for(int x =0; x < num_x_bins; x++)
    for(int y=0; y< num_y_bins; y++)
      {
	surround_valid=0;
	sum=0;
	for(int xx = x-1; xx < x+2 ; xx++)
	  for(int yy = y-1; yy < y+2; yy++)
	    {
	      if((xx>=0&&xx<num_x_bins&&yy>=0&&yy<num_y_bins)&&(x!=xx||y!=yy))
		{
		  if(fr_map[get_index_from_x_and_y_bin(num_x_bins,num_y_bins,xx,yy)]!=invalid)
		    {
		      sum=+fr_map[get_index_from_x_and_y_bin(num_x_bins,num_y_bins,xx,yy)];
		      surround_valid++;
		    }
		}
	    }
	if(surround_valid>3)
	  {
	    m2[get_index_from_x_and_y_bin(num_x_bins,num_y_bins,x,y)]=sum/double(surround_valid);
	  }
	else
	  {
	    m2[get_index_from_x_and_y_bin(num_x_bins,num_y_bins,x,y)]=-1.0;
	  }
      }
  r=correlation(prog_name, fr_map, m2, num_x_bins*num_y_bins, -1.0); //
  delete[] m2;
  return r;
}
double sparsity_score(string prog_name,
		      double* fr_map,
		      double* occ_map,
		      int map_size)
{
  /////////calculation for sparsity score ////////////////
  /// see Skaggs et al. 1996, hippocampus
  /// reversed so that high score indicates high sparsity
  
  double sparsity_score=0;
  double total_occupancy=0;
  double* occupancy_probability;
  double sparsity_den=0;
  double sparsity_num=0;
  double sparsity_den_sum=0;
  double sparsity_num_sum=0;
  occupancy_probability = new  double[map_size];
  // get a map with occupancy probability
  for (int i = 0; i < map_size; i++)
    {
      if (occ_map[i] == -1.0)
	{
	  occupancy_probability[i] = -1.0;
	}
      else
	{
	  occupancy_probability[i] = occ_map[i];
	  total_occupancy = total_occupancy + occ_map[i];
	} 
    }
  for (int i = 0; i < map_size; i++)
    {
      if (occ_map[i] != -1.0)
	{
	  occupancy_probability[i] = occupancy_probability[i]/ total_occupancy;
  	} 
    }

  for (int i = 0; i < map_size; i++)
    {
      if(occupancy_probability[i] != -1.0 && fr_map[i] !=-1.0)
	{
	  if (fr_map[i] == 0)
	    {
	      sparsity_num=0;
	      sparsity_den=0;
	    }
	  else
	    { 
	      sparsity_num=occupancy_probability[i]*fr_map[i];
	      sparsity_den=occupancy_probability[i]*(fr_map[i]*fr_map[i]);
	    }
	  sparsity_num_sum=sparsity_num_sum+sparsity_num;
	  sparsity_den_sum=sparsity_den_sum+sparsity_den;
	}
      sparsity_score=(sparsity_num_sum*sparsity_num_sum)/sparsity_den_sum;
    }
  delete[] occupancy_probability;
  return 1.0-sparsity_score;
}

int num_passes_in_field(double* one_field,
			int num_x_bins,
			int num_y_bins,
			double pixels_per_bin_x,
			double pixels_per_bin_y,
			double* whl_x,
			double* whl_y,
			int whl_lines,
			int res_sampling_rate,
			int res_per_whl,
			int min_pass_duration_ms,
			int min_pass_exit_time_ms,
			double invalid)
{
  int num_passes = 0;
  int x_bin;
  int y_bin;
  int index;
  double ms_per_whl_sample=res_per_whl*1000/(double)res_sampling_rate;
  double ms_time_in=0; // consecutive time in field
  double ms_time_out=0; // consecutive time outside field
  bool animal_outside_field=true;
  bool just_entered=false;
  for (int i = 0; i < whl_lines; i++)
    {
      // get the bin on the map for that position
      if (whl_x[i]!=-1.0&&whl_y[i]!=-1.0)
	{
	  just_entered=false;
	  x_bin=(int)(whl_x[i]/pixels_per_bin_x);
	  y_bin=(int)(whl_y[i]/pixels_per_bin_y);
	  index=get_index_from_x_and_y_bin(num_x_bins,
					   num_y_bins,
					   x_bin,
					   y_bin);
	  
	  // update with current position
	  if (animal_outside_field == true)// look for an entry
	    {
	      if (one_field[index]!=invalid) // animal just got in the field 
		{
		  ms_time_in=ms_time_in+ms_per_whl_sample;
		}
	    }
	  if (animal_outside_field == false)
	    { 
	      if (one_field[index]==invalid) // animal just got out of the field
		{
		  ms_time_out=ms_time_out+ms_per_whl_sample;
		} 	 
	    }

	  if ((animal_outside_field==true)&&((int)ms_time_in>min_pass_duration_ms))
	    {
	      // consider that the animal enters the field
	      just_entered=true;
	      ms_time_in=0;
	    }
	  if ((animal_outside_field==false)&&((int)ms_time_out>min_pass_exit_time_ms))
	    { // consider that the animal has left the field
	      animal_outside_field=true;
	      num_passes++;
	      ms_time_out=0;
	    } 
	  if (just_entered==true)
	    {
	      animal_outside_field=false;
	      just_entered=false;
	    }
	}
    }
  return num_passes;
}

void pass_in_field_entry_exit_time(double* one_field,
				   int num_x_bins,
				   int num_y_bins,
				   double pixels_per_bin_x,
				   double pixels_per_bin_y,
				   double* whl_x,
				   double* whl_y,
				   int whl_lines,
				   int* entry,
				   int* exit,
				   int res_sampling_rate,
				   int res_per_whl,
				   int min_pass_duration_ms,
				   int min_pass_exit_time_ms,
				   double invalid)
{
  int num_passes = 0;
  int x_bin;
  int y_bin;
  int index;
  double ms_per_whl_sample=res_per_whl*1000/(double)res_sampling_rate;
  double ms_time_in=0; // consecutive time in field
  double ms_time_out=0; // consecutive time outside field
  bool animal_outside_field=true;
  bool just_entered=false;
  int entry_res;


  for (int i = 0; i < whl_lines; i++)
    {
      // get the bin on the map for that position
      if (whl_x[i]!=-1&&whl_y[i]!=-1)
	{
	  x_bin=(int)(whl_x[i]/pixels_per_bin_x);
	  y_bin=(int)(whl_y[i]/pixels_per_bin_y);
	  index=get_index_from_x_and_y_bin(num_x_bins,
					   num_y_bins,
					   x_bin,
					   y_bin);
	  // update with current position
	  if (animal_outside_field == true)// look for an entry
	    {
	      if (one_field[index]!=invalid) // animal just got in the field 
		{
		  ms_time_in=ms_time_in+ms_per_whl_sample;
		}
	    }
	  if (animal_outside_field == false) // look for exit of field
	    { 
	      if (one_field[index]==invalid) // animal just got out of the field
		{
		  ms_time_out=ms_time_out+ms_per_whl_sample;
		} 	 
	    }
	  if ((animal_outside_field==true)&&((int)ms_time_in>min_pass_duration_ms))
	    {
	      // consider that the animal enters the field
	      just_entered=true;
	      entry_res=((i+1)*res_per_whl)-(int)(ms_time_in*1000/res_sampling_rate);// get the time
	      ms_time_in=0;
	    }
	  if ((animal_outside_field==false)&&((int)ms_time_out>min_pass_exit_time_ms))
	    { // consider that the animal has left the field
	      exit[num_passes]=((i+1)*res_per_whl)-(int)(ms_time_out*1000/res_sampling_rate);
	      entry[num_passes]=entry_res;
	      animal_outside_field=true;
	      ms_time_out=0;
	      num_passes++;
	    } 
	  if (just_entered==true)
	    {
	      animal_outside_field=false;
	      just_entered=false;
	    }
	}
    }
  return;
}


// function that do all the work to make
// the place firing maps, so that it 
// can be used by different programs
// without having to past a lot of code
void create_place_firing_maps(string prog_name,
			      int num_bins_x,
			      int num_bins_y, 
			      double pixels_per_bin_x,
			      double pixels_per_bin_y,
			      int total_bins,
			      int* cells,
			      int num_cells,
			      double* x_whl,
			      double* y_whl,
			      int whl_lines,
			      int* res,
			      int* clu,
			      int res_lines,
			      double* x_spike,
			      double* y_spike,
			      int* start_interval,
			      int* end_interval,
			      int interval_lines,
			      double* occ_map,
			      double* all_place_fields,
			      double ms_per_sample,
			      int res_samples_per_whl_sample,
			      double smoothing_factor)
{
  int target_cell;
  double* one_place_field;
  //////////////////////////////////////////////////////////
  ///          get the x and y position of every spikes  ///          
  //////////////////////////////////////////////////////////
  spike_position(prog_name,
		 x_whl,
		 y_whl,
		 whl_lines,
		 res,
		 res_lines,
		 x_spike,
		 y_spike,
		 res_samples_per_whl_sample,
		 start_interval,
		 end_interval,
		 interval_lines);
  ///////////////////////////////////////////////////////////////////////////
  ///        get the occupancy map                                       ////
  ///////////////////////////////////////////////////////////////////////////
  occupancy_map(num_bins_x,
		num_bins_y, 
		pixels_per_bin_x,
		pixels_per_bin_y,
		x_whl,
		y_whl,
		whl_lines,
		occ_map,
		ms_per_sample,
		start_interval,
		end_interval,
		interval_lines,
		res_samples_per_whl_sample );
  // smooth the occupancy map
  smooth_double_gaussian(prog_name,occ_map,num_bins_x, num_bins_y, smoothing_factor,-1.0);

  ///////////////////////////////////////////////////////////////////////////
  ///       get the place field for every cell                           ////
  ///////////////////////////////////////////////////////////////////////////
  
  for(int i = 0; i < num_cells; i++)
    {     
      target_cell = cells[i];
      // use a pointer to place give the address for each cell
      one_place_field = all_place_fields + (i*total_bins);
      create_place_field(num_bins_x,
			 num_bins_y, 
			 pixels_per_bin_x,
			 pixels_per_bin_y,
			 x_spike, 
			 y_spike,
			 clu,
			 res_lines,
			 target_cell,
			 occ_map,
			 one_place_field);
      /// smooth the place field
      smooth_double_gaussian(prog_name,one_place_field,num_bins_x, num_bins_y, smoothing_factor,-1.0);
    }
}

void create_place_firing_maps_spike_triggered(string prog_name,
					      int num_bins_x,
					      int num_bins_y, 
					      double pixels_per_bin_x,
					      double pixels_per_bin_y,
					      int total_bins,
					      int* cells,
					      int num_cells,
					      double* x_whl,
					      double* y_whl,
					      int whl_lines,
					      int* res,
					      int* clu,
					      int res_lines,
					      double* x_spike,
					      double* y_spike,
					      int* start_interval,
					      int* end_interval,
					      int interval_lines,
					      double* all_occ_maps,
					      double* all_place_maps,
					      double ms_per_sample,
					      int res_samples_per_whl_sample,
					      double smoothing_factor,
					      double min_isi_ms,
					      double max_isi_ms,
					      int res_sampling_rate)
{
  int target_cell;
  double* one_place_map; // pointer
  double* one_occ_map; // pointer


  /////////////////////////////////////////////////////////////////////////////////
  ///          get the x and y position of every spikes  ///          
  ////////////////////////////////////////////////////////////////////////////////
  // outside intervals is set to -1 //
  spike_position(prog_name,
		 x_whl,
		 y_whl,
		 whl_lines,
		 res,
		 res_lines,
		 x_spike,
		 y_spike,
		 res_samples_per_whl_sample,
		 start_interval,
		 end_interval,
		 interval_lines);

  ///////////////////////////////////////////////////////////////////////////
  /// get spike_triggered_occupancy_map        ////
  /// unique for each cell                                   ////
  //////////////////////////////////////////////////////////////////////////
  for(int i = 0; i < num_cells; i++)
    {     
      target_cell = cells[i];
      // use a pointer to place give the address for each cell
      one_occ_map = all_occ_maps + (i*total_bins);
      spike_triggered_occupancy_map(num_bins_x,
				    num_bins_y, 
				    pixels_per_bin_x,
				    pixels_per_bin_y,
				    x_whl,
				    y_whl,
				    whl_lines,
				    one_occ_map,
				    ms_per_sample,
				    start_interval,
				    end_interval,
				    interval_lines,
				    res_samples_per_whl_sample,
				    res,
				    clu,
				    res_lines,
				    target_cell,
				    min_isi_ms,
				    max_isi_ms,
				    res_sampling_rate,
				    x_spike,
				    y_spike);
      
      // smooth the occupancy map
      smooth_double_gaussian(prog_name,one_occ_map,num_bins_x, num_bins_y, smoothing_factor,-1.0);
    }

  //////////////////////////////////////////////////////////////////////////////////////////////
  ///       get the spike triggered place field for every cell    ////
  //////////////////////////////////////////////////////////////////////////////////////////////
  
  for(int i = 0; i < num_cells; i++)
    {     
      target_cell = cells[i];
      // use a pointer to place give the address for each cell
      one_place_map = all_place_maps + (i*total_bins);
      one_occ_map = all_occ_maps + (i*total_bins);

      spike_triggered_place_map(num_bins_x,
				num_bins_y, 
				pixels_per_bin_x,
				pixels_per_bin_y,
				x_spike, 
				y_spike,
				res,
				clu,
				res_lines,
				target_cell,
				target_cell,
				one_occ_map,
				one_place_map,
				min_isi_ms,
				max_isi_ms,
				res_sampling_rate);
      
      /// smooth the place map
      smooth_double_gaussian(prog_name,one_place_map,num_bins_x, num_bins_y, smoothing_factor,-1.0);
    }
}


void create_hd_cross_firing_histo_spike_triggered(string prog_name,
						  int num_bins, int degrees_per_bin, 
						  int* pair1,int* pair2,int num_pairs,
						  double* hd_whd, int whd_lines,
						  int* res, int* clu, int res_lines, 
						  double* hd_spike, 
						  int* num_valid_spikes,
						  int* start_interval, int* end_interval, int interval_lines, 
						  double* all_occ_histo, double* all_hd_histo, 
						  double ms_per_sample, 
						  int res_samples_per_whd_sample, 
						  double smoothing_factor,
						  double min_isi_ms,
						  double max_isi_ms,
						  int res_sampling_rate)
{
  /*This function is for pair of cells, to do spike triggered cross correlations in head direction space*/
  int target_cell1;
  int target_cell2;
  double* one_hd_histo; // pointer
  double* one_occ_histo; // pointer
  
  // outside intervals is set to -1 //
  spike_head_direction(prog_name,
		       hd_whd,
		       whd_lines,
		       res,
		       res_lines,
		       hd_spike,
		       res_samples_per_whd_sample,
		       start_interval,
		       end_interval,
		       interval_lines);
  
  for(int i = 0; i < num_pairs; i++)
    {
      // occupancy map is relative to spikes of first cell
      target_cell1 = pair1[i];
      // use a pointer to place give the address for each cell
      one_occ_histo = all_occ_histo + (i*num_bins);
      spike_triggered_occupancy_hd_histo(num_bins,
  					 degrees_per_bin,
  					 hd_whd,
  					 whd_lines,
  					 one_occ_histo,
  					 ms_per_sample,
  					 start_interval,
  					 end_interval,
  					 interval_lines,
  					 res_samples_per_whd_sample,
  					 res,
  					 clu,
  					 res_lines,
  					 target_cell1,
					 min_isi_ms,
					 max_isi_ms,
  					 res_sampling_rate,
  					 hd_spike);
      
      
      
      
      // smooth the occupancy histogram
      smooth_double_gaussian(prog_name,one_occ_histo,num_bins, smoothing_factor,-1.0);
    }


  for(int i = 0; i < num_pairs; i++)
    {     
      target_cell1 = pair1[i];
      target_cell2 = pair2[i];
      
      // use a pointer to place give the address for each cell
      one_hd_histo = all_hd_histo + (i*num_bins);
      one_occ_histo = all_occ_histo + (i*num_bins);

      spike_triggered_hd_histo(num_bins,degrees_per_bin, 
			       hd_spike,
			       num_valid_spikes[i],
			       res, clu, res_lines, 
			       target_cell1, target_cell2, 
			       one_occ_histo,one_hd_histo,
			       min_isi_ms,max_isi_ms,res_sampling_rate);
      
      /// smooth the hd histo
      smooth_double_gaussian(prog_name,one_hd_histo,num_bins,smoothing_factor,-1.0);
    }

  return;
}


void create_hd_firing_histo_spike_triggered(string prog_name,
					    int num_bins, int degrees_per_bin, 
					    int* cells,int num_cells,
					    double* hd_whd, int whd_lines,
					    int* res, int* clu, int res_lines, 
					    double* hd_spike, 
					    int* num_valid_spikes,
					    int* start_interval, int* end_interval, int interval_lines, 
					    double* all_occ_histo, double* all_hd_histo, 
					    double ms_per_sample, 
					    int res_samples_per_whd_sample, 
					    double smoothing_factor,
					    double min_isi_ms,
					    double max_isi_ms,
					    int res_sampling_rate)
{
  /*This function to do spike triggered rate x hd histogram of single cells */
  int target_cell;
  double* one_hd_histo; // pointer
  double* one_occ_histo; // pointer
  
  // outside intervals is set to -1 //
  spike_head_direction(prog_name,
		       hd_whd,
		       whd_lines,
		       res,
		       res_lines,
		       hd_spike,
		       res_samples_per_whd_sample,
		       start_interval,
		       end_interval,
		       interval_lines);
    
  for(int i = 0; i < num_cells; i++)
    {
      // occupancy map is relative to spikes of first cell
      target_cell = cells[i];
      // use a pointer to place give the address for each cell
      one_occ_histo = all_occ_histo + (i*num_bins);
      spike_triggered_occupancy_hd_histo(num_bins,
  					 degrees_per_bin,
  					 hd_whd,
  					 whd_lines,
  					 one_occ_histo,
  					 ms_per_sample,
  					 start_interval,
  					 end_interval,
  					 interval_lines,
  					 res_samples_per_whd_sample,
  					 res,
  					 clu,
  					 res_lines,
  					 target_cell,
  					 min_isi_ms,
					 max_isi_ms,
  					 res_sampling_rate,
  					 hd_spike);


      // smooth the occupancy histogram
      smooth_double_gaussian(prog_name,one_occ_histo,num_bins, smoothing_factor,-1.0);
    }


  for(int i = 0; i < num_cells; i++)
    {     
      target_cell = cells[i];
      
      // use a pointer to place give the address for each cell
      one_hd_histo = all_hd_histo + (i*num_bins);
      one_occ_histo = all_occ_histo + (i*num_bins);

      spike_triggered_hd_histo(num_bins,degrees_per_bin, 
			       hd_spike,
			       num_valid_spikes[i],
			       res, clu, res_lines, 
			       target_cell, 
			       one_occ_histo,one_hd_histo,
			       min_isi_ms,max_isi_ms,res_sampling_rate);
      
      /// smooth the hd histo
      smooth_double_gaussian(prog_name,one_hd_histo,num_bins,smoothing_factor,-1.0);
    }

  return;
}
void create_hd_firing_histo_reference_triggered(string prog_name,int num_bins, int degrees_per_bin, int* cells,int num_cells,double* hd_whd, int whd_lines,int* resr, int* clur, int reference_lines, int* res, int* clu, int res_lines, double* hd_spike,int* num_valid_spikes, int* start_interval, int* end_interval, int interval_lines, double* all_occ_histo, double* all_hd_histo, double ms_per_sample, int res_samples_per_whd_sample, double smoothing_factor,double min_isi_ms, double max_isi_ms ,int res_sampling_rate)
{
  /*This function to do spike triggered rate x hd histogram of single cells */
  int target_cell;
  double* one_hd_histo; // pointer
  double* one_occ_histo; // pointer
  
  double* hd_reference = new double[reference_lines];


  // outside intervals is set to -1 //
  spike_head_direction(prog_name,
		       hd_whd,
		       whd_lines,
		       res,
		       res_lines,
		       hd_spike,
		       res_samples_per_whd_sample,
		       start_interval,
		       end_interval,
		       interval_lines);
  spike_head_direction(prog_name,
		       hd_whd,
		       whd_lines,
		       resr,
		       reference_lines,
		       hd_reference,
		       res_samples_per_whd_sample,
		       start_interval,
		       end_interval,
		       interval_lines);

 
  for(int i = 0; i < num_cells; i++)
    {

      // occupancy map is relative to spikes of first cell
      target_cell = cells[i];
      // use a pointer to place give the address for each cell
      one_occ_histo = all_occ_histo + (i*num_bins);
      spike_triggered_occupancy_hd_histo(num_bins,
					 degrees_per_bin,
					 hd_whd,
					 whd_lines,
					 one_occ_histo,
					 ms_per_sample,
					 start_interval,
					 end_interval,
					 interval_lines,
					 res_samples_per_whd_sample,
					 resr, // use reference events instead of all spikes
					 clur, 
					 reference_lines,
					 target_cell,
					 min_isi_ms,
					 max_isi_ms,
					 res_sampling_rate,
					 hd_reference);

      // smooth the occupancy histogram
      smooth_double_gaussian(prog_name,one_occ_histo,num_bins, smoothing_factor,-1.0);
    }
  
  for(int i = 0; i < num_cells; i++)
    {     
      target_cell = cells[i];
      
      // use a pointer to place give the address for each cell
      one_hd_histo = all_hd_histo + (i*num_bins);
      one_occ_histo = all_occ_histo + (i*num_bins);

      reference_triggered_hd_histo(num_bins,degrees_per_bin, 
				   hd_spike,
				   num_valid_spikes[i],
				   resr,clur,hd_reference,reference_lines,
				   res, clu, res_lines, 
				   target_cell, 
				   one_occ_histo,one_hd_histo,
				   min_isi_ms,max_isi_ms,res_sampling_rate);
      

      /// smooth the hd histo
      smooth_double_gaussian(prog_name,one_hd_histo,num_bins,smoothing_factor,-1.0);
    }


  delete[] hd_reference;
  return;
}


void create_place_cross_firing_maps_spike_triggered(string prog_name,
						    int num_bins_x,
						    int num_bins_y, 
						    double pixels_per_bin_x,
						    double pixels_per_bin_y,
						    int total_bins,
						    int* pair1,
						    int* pair2,
						    int num_pairs,
						    double* x_whl,
						    double* y_whl,
						    int whl_lines,
						    int* res,
						    int* clu,
						    int res_lines,
						    double* x_spike,
						    double* y_spike,
						    int* start_interval,
						    int* end_interval,
						    int interval_lines,
						    double* all_occ_maps,
						    double* all_place_maps,
						    double ms_per_sample,
						    int res_samples_per_whl_sample,
						    double smoothing_factor,
						    int time_ms_around_spike,
						    int res_sampling_rate)
{
  /*This function is for pair of cells, to do spike triggered cross correlations*/
  int target_cell1;
  int target_cell2;
  double* one_place_map; // pointer
  double* one_occ_map; // pointer


  /////////////////////////////////////////////////////////////////////////////////
  ///          get the x and y position of every spikes  ///          
  ////////////////////////////////////////////////////////////////////////////////
  // outside intervals is set to -1 //
  spike_position(prog_name,
		 x_whl,
		 y_whl,
		 whl_lines,
		 res,
		 res_lines,
		 x_spike,
		 y_spike,
		 res_samples_per_whl_sample,
		 start_interval,
		 end_interval,
		 interval_lines);

  ///////////////////////////////////////////////////////////////////////////
  /// get spike_triggered_occupancy_map        ////
  /// unique for pair                                           ////
  //////////////////////////////////////////////////////////////////////////
  for(int i = 0; i < num_pairs; i++)
    {
      // occupancy map is relative to spikes of first cell
      target_cell1 = pair1[i];
      // use a pointer to place give the address for each cell
      one_occ_map = all_occ_maps + (i*total_bins);



      //      HAD TO BE COMMENTED OUT FOR COMPILING PURPOSES
      // spike_triggered_occupancy_map(num_bins_x,
      // 				    num_bins_y, 
      // 				    pixels_per_bin_x,
      // 				    pixels_per_bin_y,
      // 				    x_whl,
      // 				    y_whl,
      // 				    whl_lines,
      // 				    one_occ_map,
      // 				    ms_per_sample,
      // 				    start_interval,
      // 				    end_interval,
      // 				    interval_lines,
      // 				    res_samples_per_whl_sample,
      // 				    res,
      // 				    clu,
      // 				    res_lines,
      // 				    target_cell1,
      // 				    time_ms_around_spike,
      // 				    res_sampling_rate,
      // 				    x_spike,
      // 				    y_spike);
      
      // smooth the occupancy map
      smooth_double_gaussian(prog_name,one_occ_map,num_bins_x, num_bins_y, smoothing_factor,-1.0);
    }

  //////////////////////////////////////////////////////////////////////////////////////////////
  ///       get the spike triggered place field for every cell    ////
  //////////////////////////////////////////////////////////////////////////////////////////////
  for(int i = 0; i < num_pairs; i++)
    {     
      target_cell1 = pair1[i];
      target_cell2 = pair2[i];

      // use a pointer to place give the address for each cell
      one_place_map = all_place_maps + (i*total_bins);
      one_occ_map = all_occ_maps + (i*total_bins);
      // spike_triggered_place_map(num_bins_x,
      // 				num_bins_y, 
      // 				pixels_per_bin_x,
      // 				pixels_per_bin_y,
      // 				x_spike, 
      // 				y_spike,
      // 				res,
      // 				clu,
      // 				res_lines,
      // 				target_cell1,
      // 				target_cell2,
      // 				one_occ_map,
      // 				one_place_map,
      // 				time_ms_around_spike,
      // 				res_sampling_rate);
      
      /// smooth the place map
      smooth_double_gaussian(prog_name,one_place_map,num_bins_x, num_bins_y, smoothing_factor,-1.0);
    }
}


double field_overlap(string prog_name,double* map_one, double* map_two, int map_size,double min_peak, double threshold_field)
{
  // returns a value regarding the overlap of the fields in two maps
  double area_field_one=0;
  double area_field_two=0;
  double area_overlap=0;
  double max_one = find_max(map_size,map_one);
  double max_two = find_max(map_size,map_two);
  double threshold_one=max_one*threshold_field/100;
  double threshold_two=max_two*threshold_field/100;;
  // get the number of bins above threshold in map_one
  if (min_peak<max_one) // if there is a field...
    {
      for (int i = 0; i < map_size; i++)
	{
	  if (map_one[i]>threshold_one)
	    {
	      area_field_one++;
	    }
	}
    }
  // for the number of bins above threshold in map_two
  if (min_peak<max_two)
    {
      for (int i = 0; i < map_size; i++)
	{
	  if (map_two[i]>threshold_two)
	    {
	      area_field_two++;
	    }
	}
    }
  // get the number of bins in which both maps are in-field
  if (min_peak<max_one&&min_peak<max_two) // otherwise will be 0
    {
      for (int i = 0; i < map_size; i++)
	{
	  if (map_one[i]>threshold_one&&map_two[i]>threshold_two)
	    {
	      area_overlap++;
	    }
	}
    }
  if (area_overlap>0)
    {
      return area_overlap; // /(area_field_one+area_field_two);
    }
  else
    {
      return 0;
    }
}

double time_field_overlap(string prog_name,double* map_one, double* map_two, double* occ_map, int map_size,double min_peak, double threshold_field)
{
  // returns the time spent in the overlaping fields of two maps
  double time_overlap=0;
  double max_one = find_max(map_size,map_one);
  double max_two = find_max(map_size,map_two);
  double threshold_one=max_one*threshold_field/100;
  double threshold_two=max_two*threshold_field/100;;

  // get the time in the overlapping fields 
  if (min_peak<max_one&&min_peak<max_two) // otherwise there is no field in at least one map
    {
      for (int i = 0; i < map_size; i++)
	{
	  if (map_one[i]>threshold_one&&map_two[i]>threshold_two)
	    {
	      time_overlap=time_overlap+occ_map[i];
	    }
	}
    }
  return time_overlap;
}

int num_overlapping_fields(string prog_name, int* clu, double* low_lim, double* peak_loc, double* high_lim, int field_lines)
{
  int i,j,num_overlap;
  num_overlap=0;
 
  if(field_lines<=0)
    {
      cerr <<prog_name <<": in function num_overlapping_fields(), field_lines is smaller or equal to 0\n";
      return -1;
    }
 
  for (i=0; i<field_lines;i++)
    {
      for(j=i+1;j<field_lines;j++)
	{
	  if((high_lim[i]>low_lim[j]&&high_lim[i]<high_lim[j])||(low_lim[i]>low_lim[j]&&low_lim[i]<high_lim[j]))
	    {
	      //cerr << clu[i] << " " << clu[j] << " " << low_lim[i] << " " << high_lim[i] << " " << low_lim[j] << " " << high_lim[j] << '\n';
	      num_overlap++;
	    }
	}
    }
  return num_overlap;
}
int overlapping_fields(string prog_name, int* clu, double* low_lim, double* peak_loc, double* high_lim, int field_lines, int* clu1, int* clu2,double* low_lim_1, double* low_lim_2, double* peak_loc_1, double* peak_loc_2,double* high_lim_1, double* high_lim_2)
{
  int i,j,num_overlap;
  num_overlap=0;
  if(field_lines<=0)
    {
      cerr <<prog_name <<": in function overlapping_fields(), field_lines is smaller or equal to 0\n";
      return -1;
    }
  for (i=0; i<field_lines;i++)
    {
      for(j=i+1;j<field_lines;j++)
	{
	  if((high_lim[i]>low_lim[j]&&high_lim[i]<high_lim[j])||(low_lim[i]>low_lim[j]&&low_lim[i]<high_lim[j]))
	    {
	      clu1[num_overlap]=clu[i];
	      clu2[num_overlap]=clu[j];
	      low_lim_1[num_overlap]=low_lim[i];
	      low_lim_2[num_overlap]=low_lim[j];
	      peak_loc_1[num_overlap]=peak_loc[i];
	      peak_loc_2[num_overlap]=peak_loc[j];
	      high_lim_1[num_overlap]=high_lim[i];
	      high_lim_2[num_overlap]=high_lim[j];
	      num_overlap++;
	    }
	}
    }
  return 0;
}

int peak_distance_cm(string prog_name, double* peak_1, double* peak_2, double px_per_cm, double* distance_cm, int num_pairs)
{
  int i;
  if(num_pairs<1)
    {
      cerr <<prog_name <<": in function peak_distance_cm(), num_pairs is smaller or equal to 0\n";
      return -1;
    }
  if(px_per_cm<0)
    {
      cerr <<prog_name <<": in function peak_distance_cm(), px_per_cm < 0\n";
      return -1;
    }
  for(i=0; i < num_pairs;i++)
    {
      distance_cm[i]=(peak_2[i]-peak_1[i])/px_per_cm;
    }
  return 0;
}

int crosscorrelation_in_field(int* clu, int* res, double* x_spike, int res_lines, 
			      double* all_histo, int one_histo_size, int window_size_res, 
			      int* start_interval_index, int* end_interval_index, int interval_lines,
			      int* clu1,int* clu2,double* low_lim_1, double* low_lim_2, double* high_lim_1, double* high_lim_2,int num_pairs)
{
  int i,j;
  int* clu_mod;
  double* one_histo;
  clu_mod=new int[res_lines];
  
  // for each cell pair, 
  for (i=0; i < num_pairs; i++)
    {
      // copy the clu file into clu_mod
      for(j=0; j < res_lines;j++) 
	{
	  clu_mod[j]=clu[j];
	}
      
      // change the clu id to -1 for spikes of cell one that are not in the field of interest
      for(j=0; j < res_lines;j++) 
	{
	  if(clu[j]==clu1[i]) // first cell
	    {
	      if(x_spike[j]<low_lim_1[i]||x_spike[j]>high_lim_1[i])
		{
		  clu_mod[j]=-1;
		}
	    }
	}
      // change the clu id to -1 for spikes of cell two that are not in the field of interest
      for(j=0; j < res_lines;j++) 
	{
	  if(clu[j]==clu2[i]) // second cell
	    {
	      if(x_spike[j]<low_lim_2[i]||x_spike[j]>high_lim_2[i])
		{
		  clu_mod[j]=-1;
		}
	    }
	}

      // calculate the crosscorrelation
      one_histo=all_histo+one_histo_size*i;
      crosscorrelation(clu1[i], // cell of interest1
		       clu2[i], // cell of interest2
		       clu_mod,  
		       res, 
		       res_lines,
		       one_histo, // pointer to one histogram
		       one_histo_size, // histo_size
		       window_size_res, // size of the window_size in res value
		       start_interval_index,
		       end_interval_index,
		       interval_lines);
      
    }
  delete[] clu_mod;
  return 0;
}

int identify_border_pixels_in_occupancy_map(double* occ_map, int num_bins_x, int num_bins_y,int* border_map, int* border_x, int* border_y, int& num_bins_border)
{
  for(int i = 0; i < num_bins_x*num_bins_y;i++) // set border map to 0
    {border_map[i]=0;}
  num_bins_border=0;
  
  while(find_border_starting_point(occ_map, num_bins_x, num_bins_y,border_map,border_x,border_y,num_bins_border))
    {
      //recursive algorhythm! Inspired by conversation with Jozsef and Catherine in Vienna
      find_an_adjacent_border_pixel(occ_map, num_bins_x, num_bins_y,border_map,border_x,border_y,num_bins_border);
    }
  return 0;
}
int find_border_starting_point(double* occ_map, int num_bins_x, int num_bins_y,int*border_map,int*border_x,int* border_y,int& num_bins_border)
{
  for (int x = 0 ; x < num_bins_x; x++)
    {
      for (int y = 0; y < num_bins_y; y++)
	{
	  if (x!=0&&x!=num_bins_x-1&&y!=0&&y!=num_bins_y-1)
	    {  
	      // a starting point could be a valid pixel, with 3 non visited pixels on right, and none on the left, or reverse
	      if((border_map[((x)*num_bins_y)+y]!=1 &&
		  occ_map[((x)*num_bins_y)+y]!=-1 &&
		  occ_map[((x-1)*num_bins_y)+y-1]==-1 &&
		  occ_map[((x-1)*num_bins_y)+y]==-1 &&
		  occ_map[((x-1)*num_bins_y)+y+1]==-1 &&
		  occ_map[((x+1)*num_bins_y)+y-1]!=-1 &&
		  occ_map[((x+1)*num_bins_y)+y]!=-1 &&
		  occ_map[((x+1)*num_bins_y)+y+1]!=-1)
		 ||
		 (border_map[((x)*num_bins_y)+y]!=1 &&
		  occ_map[((x)*num_bins_y)+y]!=-1 &&
		  occ_map[((x-1)*num_bins_y)+y-1]!=-1 &&
		  occ_map[((x-1)*num_bins_y)+y]!=-1 &&
		  occ_map[((x-1)*num_bins_y)+y+1]!=-1 &&
		  occ_map[((x+1)*num_bins_y)+y-1]==-1 &&
		  occ_map[((x+1)*num_bins_y)+y]==-1 &&
		  occ_map[((x+1)*num_bins_y)+y+1]==-1))
		{
		  border_map[(x*num_bins_y)+y]=1;
		  border_x[num_bins_border]=x;
		  border_y[num_bins_border]=y;
		  num_bins_border++;
		  return 1;
		}
	      // a border pixels could have 3 non visited pixels above, and none below, or reverse
	      if((border_map[((x)*num_bins_y)+y]!=1 &&
		  occ_map[((x)*num_bins_y)+y]!=-1 &&
		  occ_map[((x-1)*num_bins_y)+y-1]==-1 &&
		  occ_map[((x)*num_bins_y)+y-1]==-1 &&
		  occ_map[((x+1)*num_bins_y)+y-1]==-1 &&
		  occ_map[((x-1)*num_bins_y)+y+1]!=-1 &&
		  occ_map[((x)*num_bins_y)+y+1]!=-1 &&
		  occ_map[((x+1)*num_bins_y)+y+1]!=-1)
		 ||
		 (border_map[((x)*num_bins_y)+y]!=1 &&
		  occ_map[((x)*num_bins_y)+y]!=-1 &&
		  occ_map[((x-1)*num_bins_y)+y-1]!=-1 &&
		  occ_map[((x)*num_bins_y)+y-1]!=-1 &&
		  occ_map[((x+1)*num_bins_y)+y-1]!=-1 &&
		  occ_map[((x-1)*num_bins_y)+y+1]==-1 &&
		  occ_map[((x)*num_bins_y)+y+1]==-1 &&
		  occ_map[((x+1)*num_bins_y)+y+1]==-1))
		{
		  border_map[(x*num_bins_y)+y]=1;
		  border_x[num_bins_border]=x;
		  border_y[num_bins_border]=y;
		  num_bins_border++;
		  return 1;
		}
	    }
	  else
	    {// border could be a visited bin on the edge of the occ map
	      if (occ_map[(x*num_bins_y)+y]!=-1&&border_map[((x)*num_bins_y)+y]!=1)
		{
		  border_map[(x*num_bins_y)+y]=1;
		  border_x[num_bins_border]=x;
		  border_y[num_bins_border]=y;
		  num_bins_border++;
		  return 1;
		}
	    }
	}
    }
  return 0;
}

int find_an_adjacent_border_pixel(double* occ_map, int num_bins_x, int num_bins_y,int*border_map,int*border_x,int* border_y,int& num_bins_border)
{
  // look for a pixels around the last added pixel that could be a border, in the 9 pixels around it
  for (int x = border_x[num_bins_border-1]-1;x<=border_x[num_bins_border-1]+1;x++)
    {
      for (int y = border_y[num_bins_border-1]-1;y<=border_y[num_bins_border-1]+1;y++)
	{
	  if(
	     ((x>0 && x<num_bins_x-1 && border_map[((x)*num_bins_y)+y]!=1 && occ_map[((x)*num_bins_y)+y]!=-1&&y<num_bins_y) // valid pixel not already border
	      &&
	      (occ_map[((x-1)*num_bins_y)+y]==-1 || occ_map[((x+1)*num_bins_y)+y]==-1))
	     || 
	     ((y>0 && y<num_bins_y-1 && border_map[((x)*num_bins_y)+y]!=1 && occ_map[((x)*num_bins_y)+y]!=-1&&x<num_bins_x) 
	      &&
	      (occ_map[(x*num_bins_y)+y-1]==-1 || occ_map[(x*num_bins_y)+y+1]==-1)))
	    {
	      assert((x*num_bins_y)+y< num_bins_x*num_bins_y);
	      border_map[(x*num_bins_y)+y]=1;
	      border_x[num_bins_border]=x;
	      border_y[num_bins_border]=y;
	      num_bins_border++;
	      find_an_adjacent_border_pixel(occ_map,num_bins_x,num_bins_y,border_map,border_x,border_y,num_bins_border);// recursive search
	      return 1;
	    }
	}
    }
  return 0;
}


int assign_wall_to_border_pixels(string prog_name, int num_bins_x, int num_bins_y, int* border_x, int* border_y, int& num_bins_border,int* wall_id,int* border_map)
{
  /* 
     function assumes that there are 2 vertical and 2 horizontal walls.
     the two vertical or horizontal walls should be in different half of the map
     We simply count the number of border pixels for each row or column of the map
     Walls should results in a high number of pixel for a given row or column
  */
  
  double* col_sum = new double[num_bins_x];
  double* row_sum = new double[num_bins_y];
  double sum,max;
  int h1=0,h2=0,v1=0,v2=0; // coordinate of the horizontal and vertical walls
  int dist_h1=0;
  int dist_h2=0;
  int dist_v1=0;
  int dist_v2=0;
  int* x;
  int* y;
  int* id;
  int num_bins_wall;

  for(int i = 0; i < num_bins_x; i++)
    {
      sum=0;
      for(int j = 0; j < num_bins_border; j++)
	{
	  if(border_x[j]==i)
	    sum++;
	}
      col_sum[i]=sum;
    }

  for(int i = 0; i < num_bins_y; i++)
    {
      sum=0;
      for(int j = 0; j < num_bins_border; j++)
	{
	  if(border_y[j]==i)
	    sum++;
	}
      row_sum[i]=sum;
    }
  
  max=0;
  for(int i = 0; i < num_bins_x/2; i++)
    {
      if(col_sum[i]>max)
	{
	  max=col_sum[i];
	  v1=i;
	}
    }
  max=0;
  for(int i = num_bins_x/2; i < num_bins_x; i++)
    {
      if(col_sum[i]>max)
	{
	  max=col_sum[i];
	  v2=i;
	}
    }
  max=0;
  for(int i = 0; i < num_bins_y/2; i++)
    {
      if(row_sum[i]>max)
	{
	  max=row_sum[i];
	  h1=i;
	}
    }
  max=0;
  for(int i = num_bins_y/2; i < num_bins_y; i++)
    {
      if(row_sum[i]>max)
	{
	  max=row_sum[i];
	  h2=i;
	}
    }
    
  for(int i =0; i < num_bins_border;i++)
    wall_id[i]=-1;
  
  /*
  cerr << " v1:" << v1 
       << " v2:" << v2
       << " h1:" << h1
       << " h2:" << h2 << '\n';
  */

  for(int i =0; i < num_bins_border;i++)
    {
      dist_v1=sqrt((border_x[i]-v1)*(border_x[i]-v1));
      dist_v2=sqrt((border_x[i]-v2)*(border_x[i]-v2));
      dist_h1=sqrt((border_y[i]-h1)*(border_y[i]-h1));
      dist_h2=sqrt((border_y[i]-h2)*(border_y[i]-h2));

      if(dist_v1<2)
	wall_id[i]=0;
      if(dist_v2<2)
	wall_id[i]=1;
      if(dist_h1<2)
	wall_id[i]=2;
      if(dist_h2<2)
	wall_id[i]=3;
      /*
      cerr << border_x[i] << " " << border_y[i] 
	   << " dv1:" << dist_v1 
	   << " dv2:" << dist_v2
	   << " dh1:" << dist_h1
	   << " dh1:" << dist_h2
	   << " wall_id:" << wall_id[i] << '\n';
      */	
    }
  
  // if a pixels is not associated to a wall, remove it from the border_map;
  for(int i =0; i < num_bins_border;i++)
    {
      if(wall_id[i]==-1)
	{
	  border_map[(border_x[i]*num_bins_y)+border_y[i]]=0;
	}
    }

  
  // remove border pixels that are not close to a wall
  x = new int[num_bins_border];
  y = new int[num_bins_border];
  id = new int[num_bins_border];
  num_bins_wall=0;
  

  for(int i =0; i < num_bins_border;i++)
    {
      if(wall_id[i]!=-1)
	{
	  x[num_bins_wall]=border_x[i];
	  y[num_bins_wall]=border_y[i];
	  id[num_bins_wall]=wall_id[i];
	  num_bins_wall++;
	}
    }
  for(int i = 0; i < num_bins_wall; i++)
    {
      border_x[i]=x[i];
      border_y[i]=y[i];
      wall_id[i]=id[i];
    }
  
  num_bins_border=num_bins_wall;

  delete[] col_sum;
  delete[] row_sum;
  delete[] x;
  delete[] y;
  delete[] id;
  return 0;
}


int shift_map_within_valid_range_x(int num_bins_x, int num_bins_y, double* occ_map,double* one_place_field, int num_x_bins_shift)
{
  /* 
     function to shift the valid firing rate bins to a different location within valid position in the occupancy map.

     will use circular borders (end is beginning) in the x direction

     it does not keep the integrety of the map if the area is not a rectangle, align with the bins     
  */
  int total_bins=num_bins_x*num_bins_y;
  if (total_bins <= 0)
    {
      cerr << "shift_map_within_valid_range: num_bins_x*num_bins_y <= 0\n";
      return 1;
    }
  if (num_bins_x<1)
    {
      cerr << "shift_map_within_valid_range: num_bins_x<1\n";
      return 1;
    }

  double* shifted_map;
  int* range_x_for_rows;
  int* start_x_for_rows;
  int* end_x_for_rows;
  int found;
  
  shifted_map=new double [total_bins];
  range_x_for_rows = new int [num_bins_y]; // get the range of valid bins for each row in the occupancy map 
  start_x_for_rows = new int [num_bins_y];
  end_x_for_rows = new int [num_bins_y] ;
  
  // set all bins to -1 in the shifted map
  set_array_to_value (shifted_map, total_bins, -1);
  // set all bins that are not -1 in occupancy map to 0
  for(int i = 0; i < total_bins; i++)
    {
      if(occ_map[i]!=-1)
	{
	  shifted_map[i]=0;
	}
    }


  for(int y = 0; y < num_bins_y; y++) // loop for each row
    {
      start_x_for_rows[y]=0;
      end_x_for_rows[y]=0;
      range_x_for_rows[y]=0;
      found=0;
      // find first valid occupancy value, last valid occupancy value and range
      for(int x = 0; x < num_bins_x;x++) 
	{
	  if(occ_map[get_index_from_x_and_y_bin(num_bins_x, num_bins_y, x,y)]!=-1)
	    {
	      if(found==0)
		{
		  start_x_for_rows[y]=x;
		  found++;
		}
	      end_x_for_rows[y]=x;
	    }
	}
      range_x_for_rows[y]=end_x_for_rows[y]-start_x_for_rows[y];
    }

  // now do the translation of the pixels
  int new_x;
  for(int x = 0; x < num_bins_x; x++) 
      {
	for(int y = 0; y < num_bins_y;y++) 
	  {
	    if (occ_map[get_index_from_x_and_y_bin(num_bins_x, num_bins_y, x,y)]!=-1)
	      {
		//		cout << "at x = " << x << " and y = " << y << " range = " << range_x_for_rows[y] << '\n';
		// move the pixel within that row

		if (range_x_for_rows[y]!=0)
		  {
		    new_x= x+(num_x_bins_shift%range_x_for_rows[y]);
		    if(new_x>end_x_for_rows[y])
		      {                
			new_x=(new_x-end_x_for_rows[y])+start_x_for_rows[y];
		      }
		    if(new_x<start_x_for_rows[y])
		      {
			new_x=end_x_for_rows[y]-(start_x_for_rows[y]-new_x);
		      }
		  }
		else
		  {
		    new_x=x;
		  }
		/*
		cout << "x: " << x << " y: " << y << "\n";
		cout << "possible x range at y:" << y << " start: " << start_x_for_rows[y] << " end: " << end_x_for_rows[y] << " range: " << range_x_for_rows[y] << '\n';
		cout << "num_x_bins_shift: " << num_x_bins_shift << '\n';
		cout << "new_x: " << new_x << '\n'; 
		*/
		if(new_x<start_x_for_rows[y])
		  {
		    cerr << "shift_map_within_valid_range: new_x<start_x_for_rows[y]\n";
		    cerr << new_x << " " << start_x_for_rows[y] << '\n';
		    return 1;
		  }
		if(new_x>end_x_for_rows[y])
		  {
		    cerr << "shift_map_within_valid_range: new_x>end_x_for_rows[y]\n";
		    cerr << new_x << " " << end_x_for_rows[y] << '\n';
		    return 1;
		  }
		if(occ_map[get_index_from_x_and_y_bin(num_bins_x, num_bins_y, new_x,y)]!=-1)
		  {
		    shifted_map[get_index_from_x_and_y_bin(num_bins_x, num_bins_y, new_x,y)]=one_place_field[get_index_from_x_and_y_bin(num_bins_x, num_bins_y, x,y)];
		  }
	      }
	  }
      }
    // copy back shifted map to one_place_field map
    for(int i = 0; i < total_bins; i++)
      {
	one_place_field[i]=shifted_map[i];
      }
    delete[] shifted_map;
    delete[] range_x_for_rows;
    delete[] start_x_for_rows;
    delete[] end_x_for_rows;
    return 0;
}

void shrink_map(double* map, int x_size, int y_size, double* smap, int& sx, int& sy,double invalid)
{
  // smap is shrinked map, sx ans sy are size of x and y dimensions used in smap
  // smap should be already allocated to the same size as map
  /* from
     XXXXXXXXX
     XXXOOOXXX
     XXXOOOXXX
     XXXXXXXXXX
     to
     OOO
     OOO
  */
  int minx=x_size;
  int maxx = 0;
  int miny=y_size;
  int maxy= 0;
  for(int x =0; x<x_size; x++)
    for(int y=0;y<y_size;y++)
      {
	if(map[((x*y_size) + y)]!=invalid)
	  {
	    if(x<minx)minx=x;
	    if(y<miny)miny=y;
	    if(x>maxx)maxx=x;
	    if(y>maxy)maxy=y;
	  }
      }
  sx=maxx-minx;
  sy=maxy-miny;
  set_array_to_value (smap, sx*sy, invalid);
  for(int x =0; x<x_size; x++)
    for(int y=0;y<y_size;y++)
      {
	if(map[((x*y_size) + y)]!=invalid)
	  {
	    smap[(((x-minx)*sy) + (y-miny))]=map[((x*y_size) + y)];
	  }
      }
  return;
}

int detect_head_turns_peak(double* hd, 
			   int size, 
			   int window_size, 
			   int window_slide, 
			   double threshold, 
			   double* amplitude, 
			   int* whl_index,
			   int& num_ht)
{
  double bl1; // baseline
  double bl2;
  double peak;
  int total_windows=window_size*3;
  double* ptr;
  int index=0;
  num_ht=0;

  while(index<size-total_windows)
    {
      ptr=hd+index;
      bl1=find_min(window_size,ptr);
      ptr=hd+index+window_size;
      peak=find_max(window_size,ptr);
      ptr=hd+index+(window_size*2);
      bl2=find_min(window_size,ptr);

      if(peak-bl1>threshold&&peak-bl2>threshold) // event detected
	{
	  ptr=hd+index+window_size; // get the middle window
	  whl_index[num_ht]=find_max_index(window_size,ptr)+index+window_size;
	  amplitude[num_ht]= ((peak-bl1)+(peak-bl2))/2;
	  num_ht++;
	  index=index+window_size*2; // the peak should not be counted twice
	}
      else
	{
	  index=index+window_slide;
	}
    }
  return 0;
}
int detect_head_turns_trough(double* hd, 
			     int size, 
			     int window_size, 
			     int window_slide, 
			     double threshold, 
			     double* amplitude, 
			     int* whl_index,
			     int& num_ht)
{
  double bl1; // baseline
  double bl2;
  double trough;
  int total_windows=window_size*3;
  double* ptr;
  int index=0;
  num_ht=0;

  while(index<size-total_windows)
    {
      ptr=hd+index;
      bl1=find_max(window_size,ptr);
      ptr=hd+index+window_size;
      trough=find_min(window_size,ptr);
      ptr=hd+index+(window_size*2);
      bl2=find_max(window_size,ptr);

      if(bl1-trough>threshold&&bl2-trough>threshold) // event detected
	{
	  ptr=hd+index+window_size;
	  whl_index[num_ht]=find_min_index(window_size,ptr)+index+window_size;
	  amplitude[num_ht]= ((bl1-trough)+(bl2-trough))/2;
	  //cerr << bl1 << " " << peak << " " << bl2 << " diff1:" << peak-bl1 << " diff2:" << peak-bl2 << " whl_index:" << whl_index[num_ht] << " amplitude:" << amplitude[num_ht] << " num:" << num_ht << "\n";
	  num_ht++;
	  index=index+window_size*2; // the peak should not be counted twice
	}
      else
	{
	  index=index+window_slide;
	}
    }
  return 0;
}




/*
bool speed_in_windows(string prog_name,
		      int window_size_res,
		      double* speed,
		      int speed_lines,
		      double* instantaneous_speed,
		      int number_windows,
		      int* start_interval,
		      int* end_interval,
		      int interval_lines,
		      int& num_valid_windows)
{
  // returns an array with the speed in each time window
  // the function works only on the intervals given
  num_valid_windows=0;
  int start_win, end_win;
  set_array_to_value(instantaneous_speed,number_windows,-1);
  
  // loop for each interval
  for (int j = 0; j < interval_lines;j++)
    {
      
      // set the first window at the beginning of interval
      start_win_index=start_interval_index[j];
      start_win=res[start_interval_index[j]];
      end_win=start_win+window_size_res;
      
      if(end_interval_index[j]==res_lines)
	{
	  end_interval_index[j]=end_interval_index[j]-1;
	}
      
      
      // as long as the beginning of the window is within the interval
      // warning: the end of window might be after the end of interval, 
      // but the spike occurring after the end of the interval won't be added
      while(start_win<res[end_interval_index[j]])
	{
	  // get number of spikes that fall in window and interval
	  res_index=start_win_index;
	  while (res[res_index]<end_win&&res[res_index]<res[end_interval_index[j]])
	    {
	      if(clu[res_index]==cell_list[i])
		{
		  pt[win]++;
		}
	      res_index++; //next res value
	    }
	  // move to the next window
	  start_win=end_win;
	  end_win=start_win+window_size_res;
	  start_win_index=res_index;
	  win++;
	}
    }
  num_valid_windows=win;
  return true;
}
*/

void rotate_around_origine(double x, double y, double& xr, double& yr,double deg)
{
  double hypotenuse;
  double current_angle;
  double new_angle;
  double new_angle_radian;
  double x_adjacent;
  double y_opposite;

  // get location relative to middle of data
  hypotenuse=sqrt(x*x+y*y);
  current_angle=hux_heading(x,y);
  new_angle=current_angle+deg;
  if (new_angle >= 360)
    new_angle = new_angle-360;

  new_angle_radian=degree_to_radian(new_angle);
  // now we need the angle from 0 to M_PI/2 (90 deg)
  while (new_angle_radian > M_PI/2)
    new_angle_radian= new_angle_radian-M_PI/2;
  // set the new coordinates for the pixel
  if (new_angle == 0)
    {
      x_adjacent=hypotenuse;
      y_opposite=0;
    }
  if (new_angle > 0 && new_angle < 90)
    {
      x_adjacent=cos(new_angle_radian)*hypotenuse;
      y_opposite=sin(new_angle_radian)*hypotenuse;
    }
  if (new_angle == 90)
    {
      x_adjacent=0;
      y_opposite=hypotenuse;
    }
  if (new_angle > 90 && new_angle < 180)
    {
      x_adjacent=0-(cos(M_PI/2-new_angle_radian)*hypotenuse);
      y_opposite=sin(M_PI/2-new_angle_radian)*hypotenuse;
    }
  if (new_angle == 180)
    {
      x_adjacent=0-hypotenuse;
      y_opposite=0;
    }
  if (new_angle > 180 && new_angle < 270)
    {
      x_adjacent=0-(cos(new_angle_radian)*hypotenuse);
      y_opposite=0-(sin(new_angle_radian)*hypotenuse);
    }
  if (new_angle == 270)
    {
      x_adjacent=0;
      y_opposite=0-hypotenuse;
    }
  if (new_angle > 270 && new_angle < 360)
    {
      x_adjacent=cos(M_PI/2-new_angle_radian)*hypotenuse;
      y_opposite=0-(sin(M_PI/2-new_angle_radian)*hypotenuse);
    }
  xr=x_adjacent;
  yr=y_opposite;
}
