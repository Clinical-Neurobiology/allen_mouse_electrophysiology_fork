/******************************************************
Functions to smooth arrays of data 

The arrays can be 1 or 2d
*******************************************************/
#include <cstdlib>
#include <iostream>
#include <math.h>
#include "libelectro.h"
using namespace std;
void smooth_double_gaussian(string prog_name,double* array, int array_size, double smooth, double invalid)
{
  /* Smooth a double array of size "arraysize" using a Gaussian kernal
     Arguments:
        double *array         pointer to data to be smoothed (memory must be pre-allocated)
        int size              number of elements in original array
        int smooth            standard deviation of the kernel
        int invalid           invalid data value to be excluded from smoothing

	the gaussian kernel has a size of 3 standard deviation on both side of the middle
  */
  if(array_size<=0)
    {
      cerr << prog_name << " in smooth_double_gaussian size of data <=0\n"
	   << "no smoothing applied\n";
      return;
    }
  if(smooth==0)
    {
      return; // do nothing 
    }
  if(smooth<=0)
    {
      cerr << prog_name << " in smooth_double_gaussian standard deviation of gaussian kernel is <= 0\n"
	   << "no smoothing applied\n";
      return;
    }
  int num_standard_deviations_in_kernel=3;
  int kernel_size=((int)(smooth*num_standard_deviations_in_kernel*2))+1; // for both side
  if (kernel_size%2!=1) // should be an odd number
    {
      kernel_size++;
    }
  double* kernel;
  double* results;
  double sum_weight;
  double sum_value;
  int index_value_for_kernel;
  // make a gaussian kernel
  kernel=new double [kernel_size];
  results = new double [array_size];
  gaussian_kernel(prog_name,
		  kernel,
		  kernel_size,
		  smooth);// standard deviation in kernel
  // for each bin of the array
  for(int i = 0; i < array_size; i++)
    {
      sum_weight=0;
      sum_value=0;
      // do the sum of kernel_weight*value_array
      for (int j = 0; j < kernel_size; j++)
	{
	  index_value_for_kernel=i-((kernel_size-1)/2)+j;
	  if (index_value_for_kernel>=0&&index_value_for_kernel<array_size)
	    {
	      if(array[index_value_for_kernel]!=invalid)
		{
		  sum_weight=sum_weight+kernel[j]; // to know the total weigth from kernel that was used
		  sum_value=sum_value+(array[index_value_for_kernel]*kernel[j]); // sum of weigthed value
		}
	    }
	}
      results[i]=sum_value/sum_weight;
    }
  // copy the results to array
  for(int i = 0; i < array_size; i++)
    {
      // if the value was invalid, then leave as it is
      if (array[i]!=invalid)
	{
	  array[i]=results[i];
	}
    }
  delete[] kernel;
  delete[] results;
}
void smooth_double_gaussian_degrees(string prog_name,double* array, int array_size,double smooth, double invalid)
{
  /* Smooth a double array of size "arraysize" using a Gaussian kernal
     Arguments:
     double *array         pointer to data to be smoothed (memory must be pre-allocated)
     int size              number of elements in original array
     int smooth            standard deviation of the kernel
     int invalid           invalid data value to be excluded from smoothing
     
     the gaussian kernel has a size of 3 standard deviation on both side of the middle

     the degrees are changed to radians, then we get the cos and sin of the radians, then smooth the cos and sin, get back the radian with acos and asin and then the degree
  */

  double* s;
  double* c;
  if(array_size<=0)
    return;
  if(smooth<=0)
    return;
  
  s = new double[array_size];
  c = new double[array_size];
  
  // check on the input data
  for(int i =0; i < array_size;i++)
    {
      if(array[i]!=-1.0&&array[i]<0)
	{
	  cerr << prog_name << ": function smooth_double_gaussian_degrees, there are values that are not -1 and negative\n";
	  return;
	}
      if(array[i]>360)
	{
	  cerr << prog_name << ": function smooth_double_gaussian_degrees, there are values that are larger than 360\n";
	  return;
	}
    }

    for(int i =0; i < array_size;i++)
    {
      if(array[i]==-1.0)
	{
	  c[i]=-1.0;
	  s[i]=-1.0;
	}
      else
	{
	  c[i]=cos(array[i]/180*M_PI);
	  s[i]=sin(array[i]/180*M_PI);
	}
    }

    // smooth the two linear arrays
    smooth_double_gaussian(prog_name,c,array_size,smooth,invalid);
    smooth_double_gaussian(prog_name,s,array_size,smooth,invalid);
    
    // get back the degree
    for(int i =0; i < array_size;i++)
    {
      if(array[i]!=-1)
	{
	  if(s[i]>=0)
	    array[i]=acos(c[i])*180/M_PI;
	  if(s[i]<0)
	    array[i]=360-(acos(c[i])*180/M_PI);
	}
    }
    delete[] c;
    delete[] s;
    return;
}








void smooth_double_gaussian_circular(string prog_name,double* array, int array_size, double smooth, double invalid)
{
  /* Smooth a double array of size "arraysize" using a Gaussian kernal
     Arguments:
        double *array         pointer to data to be smoothed (memory must be pre-allocated)
        int size              number of elements in original array
        int smooth            standard deviation of the kernel
        int invalid           invalid data value to be excluded from smoothing

	the gaussian kernel has a size of 3 standard deviation on both side of the middle
  */
  if(array_size<=0)
    {
      cerr << prog_name << " in smooth_double_gaussian_circular size of data <=0\n"
	   << "no smoothing applied\n";
      return;
    }
  if(smooth==0)
    {
      return; // do nothing 
    }
  if(smooth<=0)
    {
      cerr << prog_name << " in smooth_double_gaussian_circular standard deviation of gaussian kernel is <= 0\n"
	   << "no smoothing applied\n";
      return;
    }
  int num_standard_deviations_in_kernel=3;
  int kernel_size=((int)(smooth*num_standard_deviations_in_kernel*2))+1; // for both side
  if (kernel_size%2!=1) // should be an odd number
    {
      kernel_size++;
    }
  double* kernel;
  double* results;
  double sum_weight;
  double sum_value;
  int index_value_for_kernel;
  int index_value_for_kernel_wrapped;
  // make a gaussian kernel
  kernel=new double [kernel_size];
  results = new double [array_size];
  gaussian_kernel(prog_name,
		  kernel,
		  kernel_size,
		  smooth);// standard deviation in kernel
  // for each bin of the array
  for(int i = 0; i < array_size; i++)
    {
      sum_weight=0;
      sum_value=0;
      // do the sum of kernel_weight*value_array
      for (int j = 0; j < kernel_size; j++)
	{
	  index_value_for_kernel=i-((kernel_size-1)/2)+j;
	  if (index_value_for_kernel>=0&&index_value_for_kernel<array_size)
	    {
	      if(array[index_value_for_kernel]!=invalid)
		{
		  sum_weight=sum_weight+kernel[j]; // to know the total weigth from kernel that was used
		  sum_value=sum_value+(array[index_value_for_kernel]*kernel[j]); // sum of weigthed value
		}
	    }
	  else // do some wrapping
	    {
	      if(index_value_for_kernel<0)
		index_value_for_kernel_wrapped=array_size+index_value_for_kernel;
	      if(index_value_for_kernel>=array_size)
		index_value_for_kernel_wrapped=index_value_for_kernel%array_size;
	      //     cerr << i << " " << j << " " << index_value_for_kernel_wrapped << " " << index_value_for_kernel << " " << array_size << "\n";
	      if(index_value_for_kernel_wrapped<0||index_value_for_kernel_wrapped>=array_size)
		{
		  cerr << prog_name << " in smooth_double_gaussian_circular problem with wrapping function\n";
		  cerr << index_value_for_kernel_wrapped << " " << index_value_for_kernel << " " << array_size << "\n";
		  return;
		}
	      if(array[index_value_for_kernel]!=invalid)
		{
		  sum_weight=sum_weight+kernel[j]; // to know the total weigth from kernel that was used
		  sum_value=sum_value+(array[index_value_for_kernel_wrapped]*kernel[j]); // sum of weigthed value
		}
	    }
	}
      results[i]=sum_value/sum_weight;
    }
  // copy the results to array
  for(int i = 0; i < array_size; i++)
    {
      // if the value was invalid, then leave as it is
      if (array[i]!=invalid)
	{
	  array[i]=results[i];
	}
    }
  delete[] kernel;
  delete[] results;
}


void smooth_double_gaussian(string prog_name,double* array, int x_size,int y_size, double smooth, double invalid)
{
  /* Smooth a 2d array of size "x_size*y_size" using a Gaussian kernal
     Arguments:
        double *array         pointer to data to be smoothed (memory must be pre-allocated)
        int x_size              number of x bins in original array
        int y_size              number of y bins in original array
        int smooth            standard deviation of the kernel
        int invalid           invalid data value to be excluded from smoothing

	the gaussian kernel has a size of 3 standard deviation on both side of the middle
  */
  if(x_size<=0 || y_size<=0)
    {
      cerr << prog_name << " in smooth_double_gaussian x_size or y_size of data <=0\n"
	   << "no smoothing applied\n";
      return;
    }
  if(smooth==0)
    {
      return; // do nothing 
    }
  if(smooth<=0)
    {
      cerr << prog_name << " in smooth_double_gaussian standard deviation of gaussian kernel is <= 0\n"
	   << "no smoothing applied\n";
      return;
    }

  int num_standard_deviations_in_kernel=3;

  // I am here
  int kernel_size_x=((int)(smooth*num_standard_deviations_in_kernel*2))+1; // for both side
  int kernel_size_y=((int)(smooth*num_standard_deviations_in_kernel*2))+1; // for both side
  if (kernel_size_x%2!=1) // should be an odd number
    { kernel_size_x++; }
  if (kernel_size_y%2!=1) // should be an odd number
    { kernel_size_y++; }
  int kernel_size=kernel_size_x*kernel_size_y;
  double* kernel; // for the gaussian kernel
  double* results; // to store the temporary results 
  double sum_weight;
  double sum_value;
  int x_index_value_for_kernel;
  int y_index_value_for_kernel;
  // make a gaussian kernel
  kernel=new double [kernel_size]; // size of kernel
  results = new double [x_size*y_size]; // size of original map
  gaussian_kernel(prog_name,
		  kernel,
		  kernel_size_x,
		  kernel_size_y,
		  smooth);// standard deviation in kernel

  // for each x bin
  for(int x = 0; x < x_size; x++)
    {
      // for each y bin
      for (int y = 0; y < y_size; y++)
	{
	  sum_weight=0;
	  sum_value=0;
	  // loop for all the bins in the kernel
	  for (int xx = 0; xx < kernel_size_x; xx++)
	    {
	      for (int yy = 0; yy < kernel_size_y; yy++)
		{                       
		  // find the bin in the data that correspond for that bin in the kernel
		  x_index_value_for_kernel=x-((kernel_size_x-1)/2)+xx;
		  y_index_value_for_kernel=y-((kernel_size_y-1)/2)+yy;
		  // check if that bin is within the original map
		  if (x_index_value_for_kernel>=0 && x_index_value_for_kernel<x_size &&
		      y_index_value_for_kernel>=0 && y_index_value_for_kernel<y_size)
		    {
		      if(array[x_index_value_for_kernel*y_size+y_index_value_for_kernel]!=invalid)
			{
			  sum_weight=sum_weight+kernel[(xx*kernel_size_y)+yy]; //total weigth from kernel that was used
			  sum_value=sum_value+(array[x_index_value_for_kernel*y_size+y_index_value_for_kernel] *
					       kernel[xx*kernel_size_y+yy]); // sum of weigthed value
			}
		    }
		}
	    }
	  // we have looped for the entire kernel, now save the value in results array
	  results[x*y_size+y]=sum_value/sum_weight;
	}
    }
  // copy the results to array
  for(int i = 0; i < x_size*y_size; i++)
    {
      // if the value was invalid, then leave as it is
      if (array[i]!=invalid)
	{
	  array[i]=results[i];
	}
    }
  delete[] kernel;
  delete[] results;
}


void smooth_gauss_x_only(double *data, int num_bins_x, int num_bins_y, int smoothing_factor,double invalid)
{
  /* this function smooths the data only in one direction in a 2d map.*/
  int index;
  double* one_row;
  one_row = new double[num_bins_x];
  for(int y=0; y< num_bins_y; y++)
    {
      // fill one_row with the data 
      for (int x= 0; x < num_bins_x; x++)
	{
	  index = (x * num_bins_y) + y;
	  one_row[x] = data[index];
	}
      smooth_double_gaussian("prog ",one_row,num_bins_x,smoothing_factor,-1.0);
      for (int x= 0; x < num_bins_x; x++)
	{
	  index = (x * num_bins_y) + y;
	  data[index]= one_row[x];
	}
    }
  delete[] one_row;
}
