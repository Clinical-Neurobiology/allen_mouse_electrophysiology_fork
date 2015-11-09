#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <iostream>
#include <assert.h>
#include <math.h>
#include "libelectro.h"
using namespace std;
double mean(int num_data, double* data)
{
  /*
    calculate the mean of array of size num_data
    return mean
    
    warning: values at -1 are ignored
  */
  double mean=0;
  double sum = 0;
  int valid = 0;
  for(int i = 0; i < num_data; i++)
    {
      if (data[i] != -1.0)
	{
	  sum = sum + data[i];
	  valid++;
	}
    }
  if(valid!=0)
    mean = sum/valid;
  else
    mean=-1.0;
  return mean;
}
double mean(int num_data, double* data, double invalid)
{
  /*
    calculate the mean of array of size num_data
    return mean
  */
  if(num_data==0)
    {
      return -1;
    }
  double mean=0;
  double sum = 0;
  int valid = 0;
  for(int i = 0; i < num_data; i++)
    {
      if (data[i] != invalid)
	{
	  sum = sum + data[i];
	  valid++;
	}
    }
  if(valid==0)
    {
      return -1.0;
    }
  mean = sum/valid;
  return mean;
}

float mean(int num_data, float* data, float invalid)
{
  if(num_data==0)
    {
      return -1;
    }
  double sum = 0;
  int valid = 0;
  for(int i = 0; i < num_data; i++)
    {
      if (data[i] != invalid)
	{
	  sum = sum + data[i];
	  valid++;
	}
    }
 
  return sum/valid;
}
double mean(int num_data, short int* data)
{
  /* calculate the mean of short int array 
     
     warning: values at -1 are ignored
  */
  if(num_data==0)
    {
      return -1;
    }
  double mean=0;
  double sum = 0;
  int valid = 0;
  for(int i = 0; i < num_data; i++)
    {
      if (data[i] != -1)
	{
	  sum = sum + data[i];
	  valid++;
	}
    }
  mean = sum/valid;
  return mean;
}
double mean(int num_data, short int* data, short int invalid)
{
  if(num_data==0)
    {
      return -1;
    }
  /* calculate the mean of short int array 
     
  */
  double mean=0;
  double sum = 0;
  int valid = 0;
  for(int i = 0; i < num_data; i++)
    {
      if (data[i] != invalid)
	{
	  sum = sum + data[i];
	  valid++;
	}
    }
  mean = sum/valid;
  return mean;
}
int compare_doubles (const void *a, const void *b)
  {
    const double *da = (const double *) a;
    const double *db = (const double *) b;
    return (*da > *db) - (*da < *db);
  }

double median(int num_data, double* data, double invalid)
{
  if(num_data<=0)
    {
      return -1;
    }
  double median=0;
  int valid=0;
  // copy valid data into a new array
  double* d = new double [num_data];
  for(int i = 0; i < num_data; i++)
    {
      if (data[i] != invalid)
	{
	  d[valid] = data[i];
	  valid++;
	}
    }
  // sort the new array of valid data
  qsort (d, valid, sizeof (double), compare_doubles);

  if ((valid%2)==0) // even
    { // mean of 6/2=3, use index 2 and 3.
      median=(d[(valid/2)-1]+d[valid/2])/2;
    }
  else // odd
    { // because 5/2=2 with integer operation
      median=d[valid/2];
    }

  delete[] d;
  return median;
}
double sum (int num_data, double* data)
{
  /* calculate the sum of an array */
  double sum = 0;
  for(int i = 0; i < num_data; i++)
    {
      sum = sum + data[i];
    }
  return sum;
}
double sum(int num_data, double* data, double invalid)
{
  /* calculate the sum of an array */
  double sum = 0;
  for(int i = 0; i < num_data; i++)
    {
      if(data[i]!=invalid)
	{
	  sum = sum + data[i];
	}
    }
  return sum;
}
double sum_of_absolute(string prog_name,
		       double* data,
		       int size,
		       double invalid)
{
  /* calculate the sum of absolute values of an array */
  double sum=0;
  for (int i = 0; i < size; i++)
    {
      if (data[i]!=invalid)
	{
	  sum=sum+sqrt(data[i]*data[i]);
	}
    }
  return sum;
}
double sum_of_product_vectors(string prog_name, 
			      double* vector_1,
			      double* vector_2,
			      int size)
{
  /*return the sum of the product of two vectors*/
  double sum=0;
  for (int i = 0; i < size; i++)
    {
      sum=sum+vector_1[i]*vector_2[i];
    }
  return sum;
}
double sum_of_product_vectors(string prog_name, 
			      short int* vector_1,
			      double* vector_2,
			      int size)
{
  /*return the sum of the product of two vectors*/
  double sum=0;
  for (int i = 0; i < size; i++)
    {
      sum=sum+vector_1[i]*vector_2[i];
    }
  return sum;
}

double sum_angular_mvt(string prog_name, double* hd, int size, double invalid)
{
  double sum=0;
  double diff;
  for (int i = 1; i < size; i++)
    {
      if(hd[i]!=-1.0&&hd[i-1]!=-1.0)
	{
	  if(hd[i]>hd[i-1])
	    {
	      diff=hd[i]-hd[i-1]; // calculate in clockwise
	      if(diff>180)// shorter counterclokwise, set to negative value
		diff=0-(360-diff);
	    }
	  else
	    {
	      diff=0-(hd[i-1]-hd[i]); // this is counterclockwise
	      if(diff < -180) // shorter clockwise
		diff=360+diff;
	    }
	  sum=sum+diff;
	}
    }
  return sum;
}
bool check_data_chronology(string prog_name, int* data, int num_lines)
{
  /*check that the data are of increasing size*/
  int previous_data=data[0];
  for (int i = 1; i < num_lines; i++)
    {
      if (previous_data>data[i])
	{
	  // print a warning and return false
	  cerr << prog_name << " data not chronologically sorted at index " << i << "\n";
	  return false;
	}
      previous_data=data[i];
    }
  return true;
}
double standard_deviation(int num_data, double* data, double invalid)
{
  /* return the standard deviation of array*/
  double sum_sq =0;
  double sum = 0;
  int valid = 0;
  if(num_data<2)
    {
      return 0;
    }
  
  for(int i = 0; i < num_data; i++)
    {
      if (data[i] != invalid)
	{
	  sum+=data[i];
	  sum_sq+=(data[i]*data[i]);
	  valid++;
	}
    }
  return sqrt( (sum_sq - ( (sum*sum) /valid))/(valid-1));
}

double standard_deviation(int num_data, double* data)
{
  /* return standard deviation 

     warning: values at -1 are ignored
  */
  double mean=0;
  double sum = 0;
  double sum_diff_sq =0;
  int valid = 0;

  if(num_data<2)
    {
      return 0;
    }
  
  for(int i = 0; i < num_data; i++)
    {
      if (data[i] != -1)
	{
	  sum = sum + data[i];
	  valid++;
	}
    }
  mean = sum/valid;
  for(int i = 0; i < num_data; i++)
    {
      if (data[i] != -1)
	{
	  sum_diff_sq = sum_diff_sq + ((data[i]-mean)*(data[i]-mean));
	}
    }
  return sqrt(sum_diff_sq/valid);
}
double standard_error(int num_data, double* data, double invalid)
{
  if(num_data>1)
    {
      /* return standard error */
      return standard_deviation(num_data,data,invalid)/sqrt(num_data);
    }
  else
    {
      return 0;
    }
}
double standard_error(int num_data, double* data)
{
   /* return standard error

     warning: values at -1 are ignored
  */
  if(num_data>1)
    {
      return standard_deviation(num_data,data)/sqrt(num_data);
    }
  else
    {
      return 0;
    }
}
int find_num_unique(int num_data, string* data)
{
  /* return number of unique string, like: sort -u | wc -l */
  int num_unique;
  num_unique = 0;
  string* list_unique;
  bool add;
  list_unique = new string [num_data];
  for(int i = 0; i < num_data; i++)
    {
      if(i == 0)
	{
	  list_unique[num_unique] = data[i];
	  num_unique++;
	}
      else
	{
	  // check if we already added that data
	  add = true;
	  for(int j = 0; j< num_unique; j++)
	    {     
	      if (list_unique[j] == data[i])
		{
		  add = false;
		} 
	    }
	  // if new, add it to the list_unique
	  if (add == true)
	    {
	      list_unique[num_unique] = data[i];
	      num_unique++;
	    }
	}
    }
  delete[] list_unique;
  return  num_unique;
}
int find_num_unique(int num_data, double* data)
{
  /* return number of unique double, like: sort -u | wc -l */
  int num_unique;
  num_unique = 0;
  double* list_unique;
  bool add;
  list_unique = new double [num_data];
  for(int i = 0; i < num_data; i++)
    {
      if(i == 0)
	{
	  list_unique[num_unique] = data[i];
	  num_unique++;
	}
      else
	{
	  // check if we already added that data
	  add = true;
	  for(int j = 0; j< num_unique; j++)
	    {     
	      if (list_unique[j] == data[i])
		{
		  add = false;
		} 
	    }
	  // if new, add it to the list_unique
	  if (add == true)
	    {
	      list_unique[num_unique] = data[i];
	      num_unique++;
	    }
	}
    }
  delete[] list_unique;
  return  num_unique;
}
int find_num_unique(int num_data, int* data)
{
  /* print the number of unique int, like: sort -u | wc -l */
  int num_unique;
  num_unique = 0;
  int* list_unique;
  bool add;
  list_unique = new int [num_data];
  for(int i = 0; i < num_data; i++)
    {
      if(i == 0)
	{
	  list_unique[num_unique] = data[i];
	  num_unique++;
	}
      else
	{
	  // check if we already added that data
	  add = true;
	  for(int j = 0; j< num_unique; j++)
	    {     
	      if (list_unique[j] == data[i])
		{
		  add = false;
		} 
	    }
	  // if new, add it to the list_unique
	  if (add == true)
	    {
	      list_unique[num_unique] = data[i];
	      num_unique++;
	    }
	}
    }
  delete[] list_unique;
  return  num_unique;
}
bool find_unique(int num_data, string* data, string* list_unique)
{ 
  /* make an array with unique values, like sort -u */
  int num_unique = 0;
  bool add;
  for(int i = 0; i < num_data; i++)
    {
      if(i == 0)
	{
	  list_unique[num_unique] = data[i];
	  num_unique++;
	}
      else
	{
	  // check if we already added that data
	  add = true;
	  for(int j = 0; j< num_unique; j++)
	    {     
	      if (list_unique[j] == data[i])
		{
		  add = false;
		} 
	    }
	  // if new, add it to the list_unique
	  if (add == true)
	    {
	      list_unique[num_unique] = data[i];
	      num_unique++;
	    }
	}
    }
  return  true;
}
bool find_unique(int num_data, int* data, int* list_unique)
{
  /* make an array with unique values, like sort -u */
  int num_unique = 0;
  bool add;
  for(int i = 0; i < num_data; i++)
    {
      if(i == 0)
	{
	  list_unique[num_unique] = data[i];
	  num_unique++;
	}
      else
	{
	  // check if we already added that data
	  add = true;
	  for(int j = 0; j< num_unique; j++)
	    {     
	      if (list_unique[j] == data[i])
		{
		  add = false;
		} 
	    }
	  // if new, add it to the list_unique
	  if (add == true)
	    {
	      list_unique[num_unique] = data[i];
	      num_unique++;
	    }
	}
    }
  return  true;
}
bool find_unique(int num_data, double* data, double* list_unique)
{ 
  /* make an array with unique values, like sort -u */
  int num_unique = 0;
  bool add;
  for(int i = 0; i < num_data; i++)
    {
      if(i == 0)
	{
	  list_unique[num_unique] = data[i];
	  num_unique++;
	}
      else
	{
	  // check if we already added that data
	  add = true;
	  for(int j = 0; j< num_unique; j++)
	    {     
	      if (list_unique[j] == data[i])
		{
		  add = false;
		} 
	    }
	  // if new, add it to the list_unique
	  if (add == true)
	    {
	      list_unique[num_unique] = data[i];
	      num_unique++;
	    }
	}
    }
  return  true;
}
short int find_max(int num_data,short int* data)
{
  /* make an array with unique values, like sort -u */
  short int max=0;
  for (int i =0; i < num_data; i++)
    {
      if (i==0)
	{
	  max=data[i];
	}
      else
	{
	  if (data[i]>max)
	    {
	      max=data[i];
	    }
	}
    }
  return max;
}
double find_max(int num_data,double* data)
{
  /* returns the maximum value in an array */
  double max=data[0];
  for (int i =1; i < num_data; i++)
    {
      if (data[i]>max)
	{
	  max=data[i];
	}
    }
  return max;
}
double find_max(int num_data,double* data, int& index)
{
  /* returns the maximum value in an array */
  double max;
  if(num_data<=0)
    {
      cerr << "find_max: size of array is " << num_data <<  "\n";
      max=-1;
      index=0;
    }
  for (int i =0; i < num_data; i++)
    {
      if (i==0)
	{
	  max=data[i];
	  index=i;
	}
      else
	{
	  if (data[i]>max)
	    {
	      max=data[i];
	      index=i;
	    }
	}
    }
  
  return max;
}
int find_max(int num_data, int* data)
{
  /* returns the maximum value in an array */
  int max=data[0];
  for (int i =1; i < num_data; i++)
    {
      if (data[i]>max)
	{
	  max=data[i];
	}
    }
  return max;
}


int find_max_index(int num_data,double* data)
{
  /* returns the index of the maximum value in an array */
  double max=data[0];
  int index=0;
  for (int i =1; i < num_data; i++)
    {
      if (data[i]>max)
	{
	  index=i;
	  max=data[i];
	}
    }
  return index;
}
int find_max_index(int num_data,int* data)
{
  /* returns the index of the maximum value in an array */
  int max=data[0];
  int index=0;
  for (int i =1; i < num_data; i++)
    {
      if (data[i]>max)
	{
	  index=i;
	  max=data[i];
	}
    }
  return index;
}

short find_min(int num_data,short* data)
{
  /* returns minimum value in an array */
  short min=data[0];
  for (int i =1; i < num_data; i++)
    {
      if (data[i]<min)
	{
	  min=data[i];
	}
    }
  return min;
}

double find_min(int num_data,double* data)
{
  /* returns minimum value in an array */
  double min=data[0];
  for (int i =1; i < num_data; i++)
    {
      if (data[i]<min)
	{
	  min=data[i];
	}
    }
  return min;
}
double find_min(int num_data,double* data,double invalid)
{
  /* returns minimum value in an array */
  bool was_assigned=false;
  double min = 0;
  for (int i =0; i < num_data; i++)
    {
      if (was_assigned==false)
	{
	  if(data[i]!=invalid)
	    {
	      min=data[i];
	      was_assigned=true;
	    }
	}
      else
	{
	  if (data[i]<min&&data[i]!=invalid)
	    {
	      min=data[i];
	    }
	}
    }
  if (was_assigned==true)
    {
      return min;
    }
  else
    {
      return invalid;
    }
}
int find_min(int num_data,int* data)
{
  /* returns minimum value in an array */
  int min=data[0];
  for (int i =1; i < num_data; i++)
    {
      if (data[i]<min)
	{
	  min=data[i];
	}
    }
  return min;
}

int find_min_index(int num_data, double* data)
{
  /* returns the index of minimum value in an array */
  double min = data[0];
  int index=0;
  for (int i =1; i < num_data; i++)
    {
      if (data[i]<min)
	{
	  index=i;
	  min=data[i];
	}
    }
  return index;
}
double z_score(int num_data,double value, double* data, double invalid)
{
  /* return a z score */
  double mean;
  double sum = 0;
  double sum_diff_sq =0;
  double standard_deviation;
  int valid = 0;
  for(int i = 0; i < num_data; i++)
    {
      if (data[i] != invalid)
	{
	  sum = sum + data[i];
	  valid++;
	}
    }
  mean = sum/valid;
  for(int i = 0; i < num_data; i++)
    {
      if (data[i] != invalid)
	{
	  sum_diff_sq = sum_diff_sq + ((data[i]-mean)*(data[i]-mean));
	}
    }
  standard_deviation=sqrt(sum_diff_sq/valid);
  return (value-mean)/standard_deviation;
}


int num_valid(string prog_name, double* array, int size)
{
  /* return the number of value not at -1 */
  int n=0;
  for (int i = 0; i < size; i++)
    {
      if (array[i]!= -1)
	{n++;}
    }
  return n;
}

int num_valid(string prog_name, double* array, int size,double invalid)
{
  /* return the number of value not at invalid */
  int n=0;
  for (int i = 0; i < size; i++)
    {
      if (array[i]!= invalid)
	{n++;}
    }
  return n;
}
int num_valid_spikes_for_cell(string prog_name, double* array, int* clu, int size,int target_cell,double invalid)
{
  int n = 0;
  for (int i = 0; i < size; i++)
    {
      if (clu[i]==target_cell&&array[i]!=invalid)
	{n++;}
    }
  return n;
}
void normalize_from_0_to_1(string prog_name, double* array,int size)
{
  /* normalize the values in an array so that it ranges from 0 to 1 */
  double min;
  double max;
  double range;
  min=find_min(size,array);
  max=find_max(size,array);
  range=max-min;
  for (int i = 0 ; i < size; i++)
    {
      array[i]=(array[i]-min)/range;
    }
}
void normalize_max_to_1(string prog_name,
			double* array,
			int size)
{
  /* set the maximum value to 1 and keep original relationships

     warning -1 is invalid by default
   */
  double max;
  max=find_max(size,array);
  for (int i = 0 ; i < size; i++)
    {
      if (array[i]!=-1)
	{
	  array[i]=array[i]/max;
	}
    }
}
void normalize_max_to_1(string prog_name,
			double* array,
			int size,
			double invalid)
{
  /* set the maximum value to 1 and keep original relationships
   */
  double max;
  max=find_max(size,array);
  if (max!=0) // do not divide by 0
    {
      for (int i = 0 ; i < size; i++)
	{
	  if (array[i]!=invalid)
	    {
	      array[i]=array[i]/max;
	    }
	}
    }
}
void normalize_min_to_0(string prog_name,double* array,int size,double invalid)
{
  // find the minimum value that is not invalid
  double min=find_min(size,array,invalid);
  for (int i = 0; i < size;i++)
    {
      if(array[i]!=invalid) array[i]=array[i]-min;
    }
}

void normalized_mean_0(int num_data, double* data)
{
  /* change the value in data array so that the mean of array is 0*/
  
  double array_mean;
  array_mean=mean(num_data,data);
  for (int i = 0; i < num_data; i++)
    {
      data[i]=data[i]-array_mean;
    }
}
double linear_mean_clu(string prog_name, int clu_id, int* clu, double* data, int size, double invalid)
{
  /* return the mean of values for a given cluster id */
  double sum=0;
  int n=0;
  for (int i = 0; i < size; i++)
    {
      if (clu[i]==clu_id && data[i]!=invalid)
	{
	  sum=sum+data[i];
	  n++;
	}
    }
  return sum/n;
}
void score_to_probability(string prog_name,
			  double* array,
			  double* result,
			  int size)
{
  /* transform an array from raw positive score to a probability score
     the sum of all value is calculated 
     the probability of one score is the score/sum_of_all*/
  double sum = 0;
  for (int i = 0 ; i < size; i++)
    {
      if (array[i]!=-1)
	{sum=sum+array[i];}
      if (array[i] != -1 && array[i] < 0)
	{
	  cerr << "score_to_probability() called by " << prog_name
	       << "; there are some negative values that are not -1\n";
	}
    }
  for (int i = 0; i < size; i++)
    {
      if (array[i] == -1)
	{
	  result[i] = -1;
	}
      if (array[i] != -1)
	{
	  if (sum==0)
	    {
	      result[i]=0;
	    }
	  if (sum!=0)
	    {
	      result[i]=array[i]/sum;
	    }
	}
    }
}

void score_to_probability(string prog_name,
			  double* array,
			  int size)
{
  /* transform an array from raw positive score to a probability score
     the sum of all value is calculated 
     the probability of one score is the score/sum_of_all*/
  double sum = 0;
  for (int i = 0 ; i < size; i++)
    {
      if (array[i]!=-1)
	{sum=sum+array[i];}
      if (array[i] != -1 && array[i] < 0)
	{
	  cerr << "score_to_probability() called by " << prog_name
	       << "; there are some negative values that are not -1\n";
	}
    }
  for (int i = 0; i < size; i++)
    {
      if (array[i] != -1)
	{
	  if (sum==0)
	    {
	      array[i]=0;
	    }
	  if (sum!=0)
	    {
	      array[i]=array[i]/sum;
	    }
	}
    }
}
void density_distribution(string prog_name, double* data, int data_size, double* dist, int dist_size, double min, double max)
{
  double interval=(max-min)/dist_size; // between dist bins
  int num_events=0; // events in histograms
  if(interval<=0)
    {
      cerr << prog_name << ", density_distribution(): interval equal or smaller than 0\n";
      return;
    }
  set_array_to_value (dist,dist_size,0);  // set all value of dist to 0
  for(int i=0; i<data_size;i++)
    {
      if(data[i]>=min&&data[i]<max)// check if value is within our dist
	{
	  num_events++;
	  dist[(int)((data[i]-min)/interval)]++;
	}
    }
  for(int i=0; i<dist_size;i++)
    {
      dist[i]=dist[i]/double(num_events);
    }
  return;
}
double correlation (string prog_name, short int* x, short int* y, int size, short int invalid)
{
  /* return the r value of a linear correlation
     see NI Fisher page 145, 6.19*/
  double sum_x=0;
  double sum_y=0;
  double mean_x=0;
  double mean_y=0;
  double sum_x_mean=0;
  double sum_y_mean=0;
  double sum_prod_diff_mean=0;
  double r;
  int n=0;
  for (int i = 0; i < size; i++)
    {
      if (x[i]!=invalid && y[i]!=invalid)
	{
	  sum_x=sum_x+x[i];
	  sum_y=sum_y+y[i];
	  n++;
	}
    }
  mean_x=sum_x/n;
  mean_y=sum_y/n;
  for (int i = 0; i < size; i++)
    {
      if (x[i]!=invalid && y[i]!=invalid)
	{
	  sum_x_mean=sum_x_mean+pow((x[i]-mean_x),2);
	  sum_y_mean=sum_y_mean+pow((y[i]-mean_y),2);
	  sum_prod_diff_mean=sum_prod_diff_mean+((x[i]-mean_x)*(y[i]-mean_y));
	}
    }
  if (sum_x_mean == 0 || sum_y_mean == 0)
    {
      r = 0;
    }
  else
    {
      r=sum_prod_diff_mean/sqrt((sum_x_mean*sum_y_mean));
    }
  if (r<-1||r>1)
    {
      cerr << prog_name <<  " problem with correlation function, value of r out of range\n";
    }
  return r;
}
double correlation (string prog_name, double* x, double* y, int size, double invalid)
{
  /* return the r value of a linear correlation
     see NI Fisher page 145, 6.19 */
  double sum_x=0;
  double sum_y=0;
  double mean_x=0;
  double mean_y=0;
  double sum_x_mean=0;
  double sum_y_mean=0;
  double sum_prod_diff_mean=0;
  double r;
  int n=0;
  for (int i = 0; i < size; i++)
    {
      if (x[i]!=invalid && y[i]!=invalid)
	{
	  sum_x=sum_x+x[i];
	  sum_y=sum_y+y[i];
	  n++;
	}
    }
  mean_x=sum_x/n;
  mean_y=sum_y/n;
  for (int i = 0; i < size; i++)
    {
      if (x[i]!=invalid && y[i]!=invalid)
	{
	  sum_x_mean=sum_x_mean+pow((x[i]-mean_x),2);
	  sum_y_mean=sum_y_mean+pow((y[i]-mean_y),2);
	  sum_prod_diff_mean=sum_prod_diff_mean+((x[i]-mean_x)*(y[i]-mean_y));
	}
    }
  if (sum_x_mean == 0 || sum_y_mean == 0)
    {
      r = 0;
    }
  else
    {
      r=sum_prod_diff_mean/sqrt((sum_x_mean*sum_y_mean));
    }
  if (r<-1||r>1)
    {
      cerr << prog_name <<  " problem with correlation function, value of r out of range\n";
    }
  return r;
}
void regression_line(string prog_name, double* x, double* y, int size,double invalid,double& a, double& b)
{
  // a = intercept
  // b = slope
  double cov_xy; // page 239 Howell
  double sum_x_times_y=0;
  double sum_x =0;
  double sum_y=0;
  double mean_x;
  double mean_y;
  double sd_x; // standard deviation
  int valid=0;
  for (int i = 0; i < size;i++)
    {
      if(x[i]!=invalid&&y[i]!=invalid)
	{
	  valid++;
	  sum_x+=x[i];
	  sum_y+=y[i];
	  sum_x_times_y+=(x[i]*y[i]);
	}
    }
  mean_x=sum_x/valid;
  mean_y=sum_y/valid;
  sd_x= standard_deviation(size,x,invalid);
  cov_xy= (sum_x_times_y  - ((sum_x*sum_y)/valid)) / (valid-1);
  b=cov_xy/(sd_x*sd_x);
  a=mean_y-(b*mean_x);
  return;
}




double partial_correlation (string prog_name, double* x, double* y, double* z, int size, double invalid)
{
  // returns the r value between x and y after removing the effect of z on both variables
  double r_xy=correlation(prog_name,x,y,size,invalid);
  double r_xz=correlation(prog_name,x,z,size,invalid);
  double r_yz=correlation(prog_name,y,z,size,invalid);
  double r_xy_z= (r_xy - (r_xz*r_yz)) / sqrt((1-(r_xz*r_xz))*(1-(r_yz*r_yz)));
  return r_xy_z;
}

double rectification(double x)
{
  if(x<0)
    {return 0;}
  else 
    {return x;}
}

double correlation (string prog_name, short int* x, double* y, int size)
{
  /* return the r value of a linear correlation
     see NI Fisher page 145, 6.19 */
  double sum_x=0;
  double sum_y=0;
  double mean_x=0;
  double mean_y=0;
  double sum_x_mean=0;
  double sum_y_mean=0;
  double sum_prod_diff_mean=0;
  double r;
  for (int i = 0; i < size; i++)
    {
      sum_x=sum_x+x[i];
      sum_y=sum_y+y[i];
    }
  mean_x=sum_x/size;
  mean_y=sum_y/size;
  for (int i = 0; i < size; i++)
    {
      sum_x_mean=sum_x_mean+pow((x[i]-mean_x),2);
      sum_y_mean=sum_y_mean+pow((y[i]-mean_y),2);
      sum_prod_diff_mean=sum_prod_diff_mean+((x[i]-mean_x)*(y[i]-mean_y));
    }
  if (sum_x_mean == 0 || sum_y_mean == 0)
    {
      r = 0;
    }
  else
    {
      r=sum_prod_diff_mean/sqrt((sum_x_mean*sum_y_mean));
    }
  if (r<-1||r>1)
    {
      cerr << prog_name <<  " problem with correlation function, value of r out of range\n";
    }
  return r;
}

bool degree_to_radian(string prog_name, double* degree, double* radian, int size)
{
  /* calculate radian from degree
     
     warning: -1 is invalid*/
  for (int i = 0; i < size; i++)
    {
      if ((degree[i]<0 || degree[i]>360) && degree[i] != -1)
	{
	  cerr << prog_name << ", function degree_to_radian(string,double*,double*,int) \n"
	       << "(degree[i]<0 || degree[i]>=360)&& degree[i] != -1): " << degree[i] << '\n';
	  radian[i] = -1;
	}
      if (degree[i] == -1)
	{
	  radian[i] = -1;
	}
      else
	{
	  radian[i]=degree[i]/180*M_PI;
	}
    }
  return true;
}

bool degree_to_radian(string prog_name, double* array, int size)
{
  /* calculate radian from degree
     overwrite the data in array 
     
     warning: -1 is invalid*/
  for (int i = 0; i < size; i++)
    {
      if ((array[i]<0|| array[i]>360) && array[i] != -1)
	{
	  cerr << prog_name << ", function degree_to_radian(string,double*,int) \n"
	       << "(array[i]<0|| array[i]>=360) && array[i] != -1: " << array[i] << '\n';
	  array[i]=-1;
	}
      if (array[i] != -1)
	{
	  array[i]=array[i]/180*M_PI;
	}
    }
  return true;
}
double degree_to_radian(double degree)
{
   /* return radian
      warning: -1 is invalid*/
  if ( (degree <0 || degree>=360) && (degree != -1))
    {
      cerr << "function degree_to_radian(double) \n"
	   << "(degree<0|| degree>=360)&&degree!=-1: " << degree << '\n';
      return -1;
    }
  if (degree == -1)
    {
      return -1;
    }
  else
    {  
      return degree/180*M_PI;
    }
}
bool radian_to_degree(string prog_name, double* radian, double* degree, int size)
{
  /* calculate degree from radian 
     
     warning: -1 is invalid*/
  for (int i = 0; i < size; i++)
    {
      if ((radian[i]<0|| radian[i]>2*M_PI) && radian[i] != -1)
	{
	  cerr << prog_name << ", function radian_to_degree(string,double*,double*,int) \n"
	       << "(radian[i]<0|| radian[i]>=2*M_PI) && radian[i] != -1: " << radian[i] << '\n';
	  degree[i] = -1;
	}
      if (radian[i] == -1)
	{
	  degree[i] = -1;
	}
      else
	{
	  degree[i]=radian[i]*180/M_PI;
	}
    }
  return true;
}
bool radian_to_degree(string prog_name, double* array, int size)
{
 /* calculate degree from radian 
     
    overwrite the array
    
    warning: -1 is invalid*/

  for (int i = 0; i < size; i++)
    {
      if ((array[i]<0|| array[i]>2*M_PI) && array[i] != -1)
	{
	  cerr << prog_name << ", function radian_to_degree(string,double*,int) \n"
	       << "(array[i]<0|| array[i]>=2*M_PI) && array[i] != -1: " << array[i] << '\n';
	  array[i] = -1;
	}
      if (array[i]!= -1)
	{
	  array[i]=array[i]*180/M_PI;
	}
    }
  return true;
}
double radian_to_degree(double radian)
{
  /* return degree */
  if ((radian < 0 || radian > 2*M_PI) && radian != -1)
    {
      cerr << "function radian_to_degree(double) \n"
	   << "(radian[i]<0|| radian[i]>=2*M_PI)&& radian !=-1: " << radian << '\n';
      return -1;
    }
  if ( radian == -1)
    {
      return -1;
    }
  else
    {
      return radian*180/M_PI;
    }
}

double mean_direction(string prog_name, 
		      double * array, // in radian
		      int size)
{ 
  /* return the mean direction of a vector of directions in radian

     see Statistical analysis of circular data by NI Fisher page 30*/
  
  double C=0; // sum cos
  double S=0; // sum sin
  int n = 0;
  double mean_direction = -1;
  for (int i = 0 ; i < size; i++)
    {
      if ((array[i] < 0 || array[i] > 2*M_PI) && array[i]!=-1)
	{
	  cerr << prog_name << " array[i] is (array[i] < 0 || array[i] > 2*M_PI)&& array[i]!=-1)\n"
	       << array[i] << '\n'
	       << "in mean_direction function, angle should be in radian\n";
	  return -1;
	}
      if (array[i]!=-1)
	{
	  S=S+sin(array[i]);
	  C=C+cos(array[i]);
	  n++;
	}
    }
  if (n!=0)
    {
      if (S > 0 && C > 0)
	{
	  mean_direction = (atan(S/C));
	}
      if (C < 0)
	{
	  mean_direction = (atan(S/C))+M_PI;
	}
      if (S < 0 && C > 0)
	{
	  mean_direction = (atan(S/C))+2*M_PI;
	}
    }
  return mean_direction; // in radian
}

double mean_vector_length(string prog_name, 
			  double * array, // in radian
			  int size)
{
  /* return mean vector length from an array of directions in radian
     see Statistical analysis of circular data by NI Fisher page 30*/
  double C=0; // sum cos
  double S=0; // sum sin
  double R=0; // length of hypothenus
  int n = 0;
  double mean_vector_length = -1;
  for (int i = 0 ; i < size; i++)
    {
      if ((array[i] < 0 || array[i] > 2*M_PI) && array[i]!=-1)
	{
	  cerr << prog_name << " array[i] is (array[i] < 0 || array[i] > 2*M_PI)&& array[i]!=-1)\n"
	       << "in circ_mean function, angle should be in radian\n";
	  return -1;
	}
      if (array[i]!=-1)
	{
	  S=S+sin(array[i]);
	  C=C+cos(array[i]);
	  n++;
	}
    }
  if (n!=0)
    {
      R=sqrt(C*C+S*S);
      mean_vector_length = R/n;
    }
  if (mean_vector_length>1|| mean_vector_length<0)
    {
      cerr << prog_name << ": in function mean_vector_length(), mean length should be between 0 and 1 but is " << mean_vector_length << '\n';
    }
  return mean_vector_length;
}

double mean_vector_length_weighted(string prog_name,double * array,double * w, int size)
{
  /* return mean vector length from an array of directions in radian
     see Statistical analysis of circular data by NI Fisher page 30*/
  double C=0; // sum cos
  double S=0; // sum sin
  double R=0; // length of hypothenus
  int n = 0;
  double wsum;
  double mean_vector_length = -1;
  for (int i = 0 ; i < size; i++)
    {
      if ((array[i] < 0 || array[i] > 2*M_PI) && array[i]!=-1)
	{
	  cerr << prog_name << " array[i] is (array[i] < 0 || array[i] > 2*M_PI)&& array[i]!=-1)\n"
	       << array[i] << '\n'
	       << "in mean_fector_length_weighted, angle should be in radian\n";
	  return -1;
	}
      if (array[i]!=-1&&w[i]!=-1)
	{
	  S=S+sin(array[i])*w[i];
	  C=C+cos(array[i])*w[i];
	  n++;
	}
    }
  if (n!=0)
    {
      R=sqrt(C*C+S*S);
      // get sum of w
      wsum=sum(size, w,-1.0);
      if(wsum>0)
	{
	  mean_vector_length = R/wsum;
	}
      else
	{
	  cerr << prog_name <<": in function mean_vector_length_weighted(), wsum <= 0\n";
	}
      if (mean_vector_length>1|| mean_vector_length<0)
	{
	  cerr << prog_name << ": in function mean_vector_length_weighted(), mean length should be between 0 and 1 but is " << mean_vector_length << '\n';
	}
    }
  return mean_vector_length;
}



double circular_variance(string prog_name, 
			 double * array, // in radian
			 int size)
{
  /* return circular variance 
     see Statistical analysis of circular data,NI Fisher page 32*/
  return (1-mean_vector_length(prog_name,array,size));
}

double circular_standard_deviation(string prog_name, 
			 double * array, // in radian
			 int size)
{
  /* return circular standard deviation 
     see statistical analysis of circular data,NI Fisher page 33*/
  double r;
  r=mean_vector_length(prog_name,array,size);
  return pow(2*(1-r),0.5);
}
double linear_circular_correlation (string prog_name, double* x, double *c, int size, double invalid)
{
  /* return the r value from a linear_circular correlation 
     see NI Fisher, page 145, equation 6.21 */
  double* sin_c;
  double* cos_c;
  double rxc;
  double rxs;
  double rcs;
  double r;
  sin_c = new double [size];
  cos_c = new double [size];
  for (int i = 0; i < size; i++)
    {
      if ((c[i] < 0 || c[i] > 2*M_PI) && c[i]!=invalid)
	{
	  cerr << prog_name << " c[i] is (c[i] < 0 || c[i] > 2*M_PI)&& c[i]!=-1)\n"
	       << "in circular_linear_correlation, angle should be in radian and was " << c[i] << '\n';
	  return -1;
	}
      if(c[i]!=invalid)
	{
	  sin_c[i]=sin(c[i]);
	  cos_c[i]=cos(c[i]);
	}
      else
	{
	  sin_c[i]=-1;
	  cos_c[i]=-1;
	}
    }
  rxc=correlation(prog_name,cos_c,x,size,invalid);
  rxs=correlation(prog_name,sin_c,x,size,invalid);
  rcs=correlation(prog_name,sin_c,cos_c,size,invalid);
  r=sqrt((pow(rxc,2)+pow(rxs,2) - 2*rxc*rxs*rcs)/(1-pow(rcs,2)));
  delete[] sin_c;
  delete[] cos_c;
  return r;
}

int num_possible_pairs(int num_cells)
{
  /* return the number of possible pairs */
  return num_cells*(num_cells-1)/2;
}
int num_possible_pairs(int size1, int size2, int* clu1, int* clu2)
{
  int num_pairs=0;
  int max_pairs=size1*size2;
  int* p1;
  int* p2;
  bool is_new;
  p1=new int [max_pairs];
  p2=new int[max_pairs];
  
  for (int i = 0; i < size1; i++)
    {
      for (int j =0; j < size2;j++)
	{
	  if(num_pairs==0)
	    {
	      if (clu1[i]!=clu2[j])
		{
		  p1[num_pairs]=clu1[i];
		  p2[num_pairs]=clu2[j];
		  num_pairs++;
		}
	    }
	  else
	    {
	      if (clu1[i]!=clu2[j])
		{
		  // check if we already had this pair
		  is_new=true;
		  for (int k = 0; k < num_pairs; k++)
		    {
		      if ((p1[k]==clu1[i]&&p2[k]==clu2[j])||(p1[k]==clu2[j]&&p2[k]==clu1[i] ))
			{
			  is_new=false;
			}
		    }
		  if(is_new)
		    {
		      p1[num_pairs]=clu1[i];
		      p2[num_pairs]=clu2[j];
		      num_pairs++;
		    }
		}
	    }
	}
    }
  delete[] p1;
  delete[] p2;
  return num_pairs;
}
void make_pairs(int size1, int size2, int* clu1, int* clu2, int* p1,int* p2)
{
  int num_pairs=0;
  bool is_new;
  for (int i = 0; i < size1; i++)
    {
      for (int j =0; j < size2;j++)
	{
	  if(num_pairs==0)
	    {
	      if (clu1[i]!=clu2[j])
		{
		  p1[num_pairs]=clu1[i];
		  p2[num_pairs]=clu2[j];
		  num_pairs++;
		}
	    }
	  else
	    {
	      if (clu1[i]!=clu2[j])
		{
		  // check if we already had this pair
		  is_new=true;
		  for (int k = 0; k < num_pairs; k++)
		    {
		      if ((p1[k]==clu1[i]&&p2[k]==clu2[j])||(p1[k]==clu2[j]&&p2[k]==clu1[i] ))
			{
			  is_new=false;
			}
		    }
		  if(is_new)
		    {
		      p1[num_pairs]=clu1[i];
		      p2[num_pairs]=clu2[j];
		      num_pairs++;
		    }
		}
	    }
	}
    }
}


void make_pairs(int num_cells, int* clu1, int* clu2)
{
  /* return all possible pairs, starting with clu = 1 until clu = num_cells

     warning: size of clu1 and clu2 should be num_cells*(num_cells-1)/2;
  */
  int j;
  int index= 0;
  for(int i = 0; i < num_cells ; i++)
    {
      j = i+1;
      while(j<num_cells)
	{
	  clu1[index]=i+1;
	  clu2[index]=j+1;
	  j++;
	  index++;
	}
      
    }
}
void make_pairs(int num_cells, int* cells, int* clu1, int* clu2)
{
 /* return possible pairs from a list of ids

     warning: size of clu1 and clu2 should be num_cells*(num_cells-1)/2;
  */
  int j;
  int index= 0;
  for(int i = 0; i < num_cells ; i++)
    {
      j = i+1;
      while(j<num_cells)
	{
	  
	  // check that this pair is unique, if not warn user
	  for (int k = 0; k < index; k++)
	    {
	      if (clu1[k]==cells[i]&&clu2[k]==cells[j])
		{
		  cerr << "in make_pairs(): one pair is not unique\n";
		  cerr << "there are probably numerous instance of the same cell in the list\n";
		}
	    }
	  clu1[index]=cells[i];
	  clu2[index]=cells[j];
	  j++;
	  index++;
	}
      
    }
}
int num_cells_in_pairs(int size,int* clu1, int*clu2)
{
  int* cells;
  int num_cells =0;
  bool is_new;
  cells = new int[size*size];
  for (int i = 0 ; i < size; i++)
    {
      if(i==0)
	{
	  cells[num_cells]=clu1[i];
	  num_cells++;
	  if(clu1[i]!=clu2[i])
	    {
	      cells[num_cells]=clu2[i];
	      num_cells++;
	    }
	}
      else
	{
	  // check if clu1[i] is new
	  is_new=true;
	  for(int j = 0; j < num_cells;j++)
	    {
	      if(clu1[i]==cells[j])
		{is_new=false;
		  j=num_cells;
		}
	    }
	  if(is_new)
	    {
	      cells[num_cells]=clu1[i];
	      num_cells++;
	    }
	  // check if clu2[i] is new
	  is_new=true;
	  for(int j = 0; j < num_cells;j++)
	    {
	      if(clu2[i]==cells[j])
		{
		  is_new=false;
		  j=num_cells;
		}
	    }
	  if(is_new)
	    {
	      cells[num_cells]=clu2[i];
	      num_cells++;
	    }
	}
    }
  delete[] cells;
  return num_cells;
}

void cell_list_from_pairs(int size,int* clu1, int*clu2,int*cells)
{
  int num_cells =0;
  bool is_new;
  for (int i = 0 ; i < size; i++)
    {
      if(i==0)
	{
	  cells[num_cells]=clu1[i];
	  num_cells++;
	  if(clu1[i]!=clu2[i])
	    {
	      cells[num_cells]=clu2[i];
	      num_cells++;
	    }
	}
      else
	{
	  // check if clu1[i] is new
	  is_new=true;
	  for(int j = 0; j < num_cells;j++)
	    {
	      if(clu1[i]==cells[j])
		{is_new=false;
		  j=num_cells;
		}
	    }
	  if(is_new)
	    {
	      cells[num_cells]=clu1[i];
	      num_cells++;
	    }
	  // check if clu2[i] is new
	  is_new=true;
	  for(int j = 0; j < num_cells;j++)
	    {
	      if(clu2[i]==cells[j])
		{
		  is_new=false;
		  j=num_cells;
		}
	    }
	  if(is_new)
	    {
	      cells[num_cells]=clu2[i];
	      num_cells++;
	    }
	}
    }
  return;
}

void set_array_to_value (int* array, int array_size, int value)
{
  /* set all the data of an array to a specific value */
  for (int i = 0; i < array_size; i++)
    {
      array[i]=value;
    }
}
void set_array_to_value (double* array, int array_size, double value)
{
  /* set all the data of an array to a specific value */
  for (int i = 0; i < array_size; i++)
    {
      array[i]=value;
    }
}
int set_random_true (bool* array, int array_size,int number_to_be_set_true)
{
  bool not_added;
  int index;
  if (array_size<number_to_be_set_true)
    {
      cerr << "set_random_true(): number_to_be_set_true is larger than array size\n";
      return 1;
    }
  // by default set all to false
  for (int i = 0; i < array_size; i++)
    {
      array[i]=false;
    }
  for (int i = 0; i < number_to_be_set_true;i++)
    {
      not_added=true;
      while(not_added)
	{
	  index=rand()%array_size;
	  assert(index>=0&&index<array_size);
	  if(array[index]==false)
	    {
	      array[index]=true;
	      not_added=false;
	    }
	}
    }
  return 0;
}

void shuffle_vector(double* data,int size,double* shuffled_data)
{
  /* shuffle the order of data randomly within a vector */
  //  srand((unsigned)time());
  double invalid=-999999; // values that is considered invalid 
  int index;
  bool valid_index;
  set_array_to_value(shuffled_data,size,invalid); // set the values to invalid
  for (int i = 0; i < size; i++)
    {
      // for each value in the original vector, find it a random place in the new vector
      // make sure that the new place was not already assigned
      valid_index=false;
      while(valid_index==false)
	{
	  index=rand()%size;
	  assert(index<size&&index>=0);
	  if (shuffled_data[index]==invalid)
	    {
	      // we found a place to put the data
	      shuffled_data[index]=data[i];
	      valid_index=true;
	    }
	}
    }
}
void shuffle_vector(double* data,
		    int size)
{
  /* shuffle the order of data randomly within a vector */
  srand((unsigned)time(0));
  double invalid=-999999; // values that is considered invalid 
  double* new_order;
  int index;
  bool valid_index;
  new_order = new double[size];
  set_array_to_value(new_order,size,invalid); // set the values to invalid
  for (int i = 0; i < size; i++)
    {
      // for each value in the original vector, find it a random place in the new vector
      // make sure that the new place was not already assigned
      valid_index=false;
      while(valid_index==false)
	{
	  index=rand()%size;
	  assert(index<size&&index>=0);
	  if (new_order[index]==invalid)
	    {
	      // we found a place to put the data
	      new_order[index]=data[i];
	      valid_index=true;
	    }
	}
    }
  // copy shuffled array to original array
  for (int i = 0; i < size; i++)
    {
      data[i]=new_order[i];
    }
  // delete memory
  delete[] new_order;
}

void shift_vector_circular_boundry_conditions(double* data, int size, double* shifted_data)
{
  // get a number from -half_size to half_size
  // unsigned int iseed = (unsigned int)time(NULL);
  //  srand(iseed);
  int shift=(rand()%size)-(size/2);
  int index=0;
  for(int i=0; i<size;i++)
    {
      if(i+shift<size&&i+shift>=0)
	{
	  index=i+shift;
	}
      if(i+shift>size)
	{
	  index=i+shift-size;
	}
      if(i+shift<0)
	{
	  index=size+i+shift;
	}
      shifted_data[index]=data[i];
    }
}



double rayleigh_test(string prog_name, 
		     double * array, // in radian
		     int size)
{
  /* calculate the p value for a rayleigh test
     see Statistical analysis of circular data by NI Fisher, page 70
     
     This tells you if the data are different from a random distribution
     of circular data. Works well when there is a unimodal distribution in data
     Tested against the R circular package
     Return the probability that the sample is random */
  double n; // number of valid value
  double r; // mean vector length
  double Z;
  double p; // estimated of p value;
  r = mean_vector_length(prog_name,array,size);
  n = num_valid(prog_name,array,size);
  Z= n*pow(r,2); // using Fisher
  p=exp(-Z) * ( 1 + ((2*Z-pow(Z,2))/(4*n)) - (24*Z-132*pow(Z,2)+76*pow(Z,3)-9*pow(Z,4))/(288*pow(n,2)));
  return p;
}
bool circ_stats_spikes(string prog_name,
		       double* deg_spike, // phase of all spikes in degrees
		       int* clu, // clu id of all spikes
		       int num_spikes, // total number of spikes
		       int* circ_n, // number of value in arrays
		       double* mean_direction, // to store the mean
		       double* mean_vector_length,
		       double* circ_standard_deviation,
		       double* rayleigh_p,
		       int num_cells) // number of cell in total
{
  /* calculate descriptive statisitcs for circular data, for a list of clusters
     this is faster to calculate it for all the cells */
  double R;
  double Z;
  double* S;
  double* C;
  double* radian_spike;

  S = new double[num_cells];
  C = new double[num_cells];
  radian_spike = new double [num_spikes];
  degree_to_radian(prog_name,deg_spike,radian_spike,num_spikes);
  for (int i = 0; i < num_cells; i++)
    {
      S[i]=0;
      C[i]=0;
      circ_n[i]=0; 
      mean_direction[i]=-1;
      mean_vector_length[i]=-1;
      circ_standard_deviation[i]=-1;
      rayleigh_p[i]=-1;
    }
  for (int i = 0; i < num_spikes; i++)
    {
      if (deg_spike[i] != -1 && clu[i] > 0) //deg -1 are not considered, cluid 0 not considered
	{
	  S[(clu[i]-1)]=S[(clu[i]-1)] + sin(radian_spike[i]);
	  C[(clu[i]-1)]=C[(clu[i]-1)] + cos(radian_spike[i]);
	  circ_n[(clu[i]-1)]++;
	}
    }
  for (int i = 0; i < num_cells; i++)
    {
      if (circ_n[i]>0)
	{
	  // get the mean
	  if (S[i] > 0 && C[i] > 0)
	    {
	      mean_direction[i] = (atan(S[i]/C[i]));
	    }
	  if (C[i] < 0)
	    {
	      mean_direction[i] = (atan(S[i]/C[i]))+M_PI;
	    }
	  if (S[i] < 0 && C[i] > 0)
	    {
	      mean_direction[i] = (atan(S[i]/C[i]))+2*M_PI;
	    }
	  mean_direction[i]= radian_to_degree( mean_direction[i]);

	  // get the mean vector length
	  R=sqrt(C[i]*C[i]+S[i]*S[i]);
	  mean_vector_length[i] = R/circ_n[i];
	  
	  // get  standard deviation
	  circ_standard_deviation[i]=pow(2*(1-mean_vector_length[i]),0.5);
	  
	  // get the rayleigh p value
	  Z= circ_n[i]*pow(mean_vector_length[i],2);
	  rayleigh_p[i]=exp(-Z)*( 1 + ( (2*Z-pow(Z,2)) /(4*circ_n[i])) - 
				  (24*Z-132*pow(double(Z),double(2))+76*pow(double(Z),double(3))-
				   9*pow(double(Z),double(4)))/(288*pow(double(circ_n[i]),double(2))));
	}
    }
  
  delete[] S;
  delete[] C;
  delete[] radian_spike;
  return true;
}

bool circ_stats_firing_rate_histogram(string prog_name,
				      double* histo,
				      int num_bins,
				      int valid_spikes,
				      double& mean_direction,  
				      double& mean_vector_length, 
				      double& rayleigh_p)
{
  /* function to get the mean direction and mean vector length out of firing rate circular histogram 
     used for head direction analysis
  */
  
  double R;
  double Z;
  double S;
  double C;
  double degree;
  double radian;
  double scaling;
  double sum_histo;
  
  S=0;
  C=0;
  mean_direction=-1;
  mean_vector_length=-1;
  rayleigh_p=-1;

  if(valid_spikes<0)
    {
      cerr << prog_name <<  ": circ_stats_firing_rate_histogram(), num_spikes = " << valid_spikes << '\n';
      return false;
    }
  for(int i = 0; i < num_bins; i++)
    {
      if (histo[i]<0&&histo[i]!=-1)
	{
	  cerr << prog_name <<  ": circ_stats_firing_rate_histogram()\n";
	  cerr << "a bin of the histo is smaller than 0 but not -1: " << histo[i] << '\n';
	  return false;
	}
    }

  // need a scaling factor so that the sum of all firing rate = num_spikes
  sum_histo=sum(num_bins, histo,-1.0);
  scaling=valid_spikes/sum_histo;

 
  for (int i = 0; i < num_bins; i++)
    {
      if(histo[i]!=-1)
	{
	  degree=(360/num_bins*i)+(360/num_bins)/2; // use the mid of that bin
	  radian=degree/180*M_PI;
	  S=S + sin(radian)*histo[i]; // need to be weighted by fr
	  C=C + cos(radian)*histo[i];// need to be weighted by fr
	}
    }

  // get the mean
  if (S > 0 && C > 0)
    {
      mean_direction = (atan(S/C));
    }
  if (C < 0)
    {
      mean_direction = (atan(S/C))+M_PI;
    }
  if (S < 0 && C > 0)
    {
      mean_direction = (atan(S/C))+2*M_PI;
    }
  mean_direction= radian_to_degree(mean_direction);

  S=S*scaling;
  C=C*scaling;

  // get the mean vector length
  R=sqrt(C*C+S*S);
  mean_vector_length = R/valid_spikes;
  
  // get the rayleigh p value
  Z= valid_spikes*pow(mean_vector_length,2);
  rayleigh_p=exp(-Z)*( 1 + ( (2*Z-pow(Z,2)) /(4*valid_spikes)) - 
		       (24*Z-132*pow(double(Z),double(2))+76*pow(double(Z),double(3))-
			9*pow(double(Z),double(4)))/(288*pow(double(valid_spikes),double(2))));
  return true;
}



double rayleighp(double z,double n) 
{
  /* from John Huxter */
  double z2,z3,z4,zz,pp;
  double p;
  zz=n*z; z2=zz*zz; z3=z2*zz; z4=z3*zz;
  pp=exp(-zz)*(1 +(2*zz-z2)/(4*n)-(24*zz-132*z2+ 76*z3 - 9*z4)/(288*n*n));
  p=pp;
  return p;
}
double zscore1tail(double x) 
{
  /* from John Huxter */
        double t,z,ans;
        z=fabs(x/sqrt(2.));
        t=1.0/(1.0+0.5*z);
        ans=t*exp(-z*z-1.26551223+t*(1.00002368+t*(0.37409196+t*(0.09678418+t*(-0.18628806+t*(0.27886807+t*(-1.13520398+t*(1.48851587+t*(-0.82215223+t*0.17087277)))))))));
        if (x>=0.0) ans=(1.-ans); else ans=(ans-1.);
        ans=0.5+ans/2; return 1-ans;
}

void hux_circircor(double *X,double *Y,int N, int linearx, double *result)
{
  /*
    X = double array of input predictors (x)
    Y = double array of values
    N = size of aforementioned arrays
    linearx = max degree value to convert predictor to, if predictor is linear
    - if linearx = 0, then the predictor is assumed to be circular and there is no conversion
    - otherwise, X data is scaled to 0-180
    result = double array to hold results
    function creates a temporary copy of the data which is transformed to radians
    can be used to correlate a linear predictor with a circular variable as well, if "linear" is set to "1"
  */	
  
  // was tested by John Huxter
  int i;
  double *tempx,*tempy,p,p1,p2;
  double m,xmin=-1,xmax=-1,M_PI180=M_PI/180.0;
  double coa,sia,cob,sib,fia,fib;
  double suma,sumb,sumc,sumd,sume,sumf,sumg,sumh,nn,are,aim,bre,bim;
  double ua,ub,va,vb,rsa,rsb,z=-999,r,aal,abe,bal,bbe;
  nn=(double)N;
  r=suma=sumb=sumc=sumd=sume=sumf=sumg=sumh=are=aim=bre=bim=0.;
  tempx = new double [(N+1)]; 
  tempy = new double [(N+1)];
  if(linearx!=0) {
    xmin=xmax=X[0];
    for(i=0;i<N;i++) {if(X[i]<xmin) xmin=X[i]; if(X[i]>xmax) xmax=X[i];} // find minimum and maximum
    m = 179.999/(xmax-xmin); 
    for(i=0;i<N;i++) tempx[i] = (X[i]-xmin)*m;
  }
  
  
  if(linearx!=0) for(i=0;i<N;i++) {tempx[i]=tempx[i]*M_PI180; tempy[i]=Y[i]*M_PI180;}
  else           for(i=0;i<N;i++) {tempx[i]=X[i]*M_PI180;     tempy[i]=Y[i]*M_PI180;}
  
  for(i=0;i<N;i++)
    {
      coa=cos(tempx[i]); cob=cos(tempy[i]);
      sia=sin(tempx[i]); sib=sin(tempy[i]);
      suma+=coa*cob; sumb+=sia*sib;
      sumc+=coa*sib; sumd+=sia*cob;
      sume+=cos(2.*tempx[i]); sumg+=cos(2.*tempy[i]);
      sumf+=sin(2.*tempx[i]); sumh+=sin(2.*tempy[i]);
      are+=cos(tempx[i]); bre+=cos(tempy[i]);
      aim+=sin(tempx[i]); bim+=sin(tempy[i]);
    }
  
  r=4.*(suma*sumb-sumc*sumd)/sqrt((nn*nn-sume*sume-sumf*sumf)*(nn*nn-sumg*sumg-sumf*sumf));
  are=are/nn; aim=aim/nn; bre=bre/nn; bim=bim/nn;
  fia=atan(aim/are); fib=atan(bim/bre); 
  if (are<0) fia+=M_PI; else if (aim<0) fia+=2.*M_PI;
  if (bre<0) fib+=M_PI; else if (bim<0) fib+=2.*M_PI;
  aal=abe=bal=bbe=0.;
  for(i=0;i<N;i++)
    {
      aal+=cos(2.*(tempx[i]-fia)); abe+=sin(2.*(tempx[i]-fia));
      bal+=cos(2.*(tempy[i]-fib)); bbe+=sin(2.*(tempy[i]-fib));
    }
  aal/=nn; abe/=nn; bal/=nn; bbe/=nn;
  ua=(1-aal*aal-abe*abe)/2.; ub=(1-bal*bal-bbe*bbe)/2.;
  rsa=are*are+aim*aim; rsb=bre*bre+bim*bim;
  p1=rayleighp(rsa,N); p2=rayleighp(rsb,N);
  if ((p1<0.05)&&(p2<0.05))
    {
      va=rsa*(1.-aal); vb=rsb*(1.-bal);
      z=sqrt(nn)*ua*ub*r/sqrt(va*vb);
      p=2.*zscore1tail(fabs(z));
    }
  else p=.5*exp(-fabs(nn*r));
  result[0]=(double)r;
  result[1]=(double)(r*r);
  result[2]=(double)z;
  result[3]=(double)p;
  result[4]=xmin;
  result[5]=xmax;
  delete[] tempx;
  delete[] tempy;
  return;
}

bool linear_circular_correlation_spikes(string prog_name,
					double* lin, // linear data
					double* circ, // in degrees
					int* clu, // clu id 
					int num_spikes, // total number of spikes
					int* cells, // cell id
					int num_cells,// number of cell in total
					double invalid,
					double* results) // array of  6 * num_cells // will return r n z p min_x max_x
{
  // function to do the correlation for two variable for a list of cells
  // use hux_circircor that was written by John Huxter
  
  // should replace hux_circircor

  double* l; // for cell specific linear data
  double* c; // for cell specific circular data
  double* res;
  int n;
  int num_res_per_cell=6; // for results
  l = new double[num_spikes];
  c = new double[num_spikes];
  for (int i = 0; i < num_cells; i++)
    {
      n=0;
      // get the valid data for that cell
      for (int j = 0; j < num_spikes; j++)
	{
	  if (clu[j]==cells[i]&& lin[j]!=invalid && circ[j]!=invalid)
	    {
	      l[n]=lin[j];
	      c[n]=circ[j];
	      n++;
	    }
	}
      // point to the results of that cell
      res=results+(num_res_per_cell*i);
      // get the r value
      hux_circircor(l,c,n,1,res);
      res[1]=n;  
    }
  delete[] l;
  delete[] c;
  return true;
}

bool linear_circular_correlation_one_cell(string prog_name,
					  double* lin, // linear data
					  double* circ, // in degrees
					  int* clu, // clu id 
					  int num_spikes, // total number of spikes
					  int target_cell, // cell id
					  double invalid,
					  double* results) // array of  6
{
  // function to do the correlation for two variable for one cell
  // use hux_circircor that was written by John Huxter

  // should replace hux_circircor
 
  double* l; // for cell specific linear data
  double* c; // for cell specific circular data
  int n;
  l = new double[num_spikes];
  c = new double[num_spikes];
  n=0;
  // get the valid data for that cell
  for (int j = 0; j < num_spikes; j++)
    {
      if (clu[j]==target_cell && lin[j]!=invalid && circ[j]!=invalid)
	{
	  l[n]=lin[j];
	  c[n]=circ[j];
	  n++;
	}
    }
  // get the r value
  hux_circircor(l,c,n,1,results);
  results[1]=n;
  delete[] l;
  delete[] c;
  return true;
}
double distance(double x1, double y1, double x2, double y2)
{
  /* returns the distance between two points: a2 + b2 = c2 */
  double diff_x_2, diff_y_2;
  diff_x_2=(x1-x2)*(x1-x2);
  diff_y_2=(y1-y2)*(y1-y2);
  return sqrt(diff_x_2+diff_y_2);
}

double direction(double x1, double y1, double x2, double y2)
{
  /* return the direction (radian) of the vector*/
  double dir;
  double dx=x2-x1;
  double dy=y2-y1;
  dir = atan((dy)/(dx));

  // correct depending in which quardran we are
  if(dy>=0&&dx<0) // second quadrant
    {
      dir=M_PI+dir;
    }
  if(dy<0&&dx<=0) // third quadrant
    {
      dir=M_PI+dir;
    }
  if(dy<0&&dx>0) // fourth quadrant
    {
      dir=(2*M_PI)+dir;
    }
  if(dir<0||dir>2*M_PI)
    cerr << "direction(), dir is <0 or > 2*M_PI (" << 2*M_PI << ")\n"
	 << "dir:" << dir << " dx:" << dx << " dy:" << dy << '\n';
  return dir;
}


int factorial(int number) 
{
  /* returns the factorial of a number, example 4! = 4*3*2*1
     use recursive calls of functions
  */
  int max_number=13; // because the number gets too big to be storred
  if (number > max_number)
    {
      //      cerr << "argument too large for accurate calculation in factorial(int)\n"
      // << "argument was " << number << " but was set to " << max_number << '\n';
      number=max_number;
    }
  int temp;
  if(number <= 1) return 1;
  temp = number * factorial(number - 1);
  return temp;
}
unsigned long factorial( unsigned long number )
{
  /* returns the factorial of a number, example 4! = 4*3*2*1
     use recursive calls of functions
  */
  unsigned long max_number=15; // because the number gets too big to be storred
  if (number > max_number)
    {
      cerr << "argument too large for accurate calculation in factorial(unsigned long)\n"
      << "argument was " << number << " but was set to " << max_number << '\n';
      number=max_number;
    }
  unsigned long temp;
  if(number <= 1) return 1;
  temp = number * factorial(number - 1);
  return temp;
}
double poisson_probability(string prog_name, int occurence_k, double expected_occurence)
{
  /* returns the probability according to a poisson distribution 
     need to be tested 
  */
  int max_occurence = 13; // for accurate calculation
  if (occurence_k < 0 || expected_occurence < 0)
    {
      cerr << prog_name << " poisson_probability(string,int,double) " 
	   << "was called from " << prog_name << '\n'
	   << "with arguments < 0; " << occurence_k << " " 
	   << expected_occurence <<'\n'
	   << "-1 was returned by the function\n";
      return -1;
    }
  if (occurence_k > max_occurence)
    {
      cerr <<"poisson_probability(string,int,double) " 
	   << "was called from " << prog_name << '\n'
	   << "with occurence_k = " << occurence_k << ", which is larger than " << max_occurence << '\n'
	   << "probability can't be calculated properly because of occurence_k! in formula...\n"
	   << "-1 was returned by the function\n";
      return -1;
    }
  double num_1, num_2;
  unsigned long deno_1;
  deno_1 = factorial((unsigned long)occurence_k); 
  num_1 = pow(expected_occurence,occurence_k);
  num_2 = pow(2.718281828,0-expected_occurence);
  return (double)(num_1*num_2/deno_1);
}

void poisson_probability (string prog_name, int* occurence_k, double* expected_occurence, double* prob, int n)
{
  /* calculates the probability according to a poisson distribution, do for arrys of size n
     results stored in prob
     need to be tested 
  */

  int max_occurence = 13; // for accurate calculation
  double num_1, num_2;
  unsigned long deno_1;
  
  if (n<0)
    {
      cerr << "poisson_probability(string,int*,double*,double*,int) "
	   << "was called from " << prog_name << '\n'
	   << "n was smaller than 0\n";
      return;
    }
  for (int i = 0; i < n ; i++)
    {
      if (occurence_k[i] > max_occurence)
	{
	  cerr <<"poisson_probability(string,int*,double*,double*,int) " 
	       << "was called from " << prog_name << '\n'
	       << "with occurence_k = " << occurence_k << ", which is larger than " << max_occurence << '\n'
	       << "probability can't be calculated properly because of occurence_k! in formula...\n"
	       << "-1 was returned by the function\n";
	  prob[i]=-1;
	    }
      else
	{
	  deno_1 = factorial((unsigned long)occurence_k[i]); 
	  num_1 = pow(expected_occurence[i],occurence_k[i]);
	  num_2 = pow(2.718281828,0-expected_occurence[i]);
	  prob[i] = num_1*num_2/deno_1;
	}
    }
}
int num_modes_circular_histogram(string prog_name,
				double* histo,
				int num_bins_total,
				int num_repetitions)
{
  /* find the number of modes in a circular histogram
     a mode is
            __
         __   __
     num_repetitions is the number of full cycles in the histogram
  */
  if (num_bins_total<2)
    {
      cerr << prog_name << " in function is_circular_histogram_unimodal\n"
	   << "the size of the histogram is < 2\n";
      return 1;
    }
  if (num_repetitions<2)
    {
      cerr << prog_name << " in function is_circular_histogram_unimodal\n"
	   << "need at least 2 repetitions in the histogram\n";
      return -1;
    }
  if (num_bins_total%num_repetitions!=0)
    {
      cerr << prog_name << " in function is_circular_histogram_unimodal\n"
	   << "num_bins_total%num_repetitions!=0\n";
      return -1;
    }
  /// use only one repetition of the histogram that is located in the middle of histogram
  int num_bins=num_bins_total/num_repetitions;
  double* histo_ptr;
  histo_ptr=histo+(num_bins_total/2)-(num_bins/2);
  int num_peaks=0;
  int index_back_one;
  int index_forward_one;
  for (int i = 0; i < num_bins; i++)
    {
      index_back_one=i-1;
      index_forward_one=i+1;
      if ((histo_ptr[i]>histo_ptr[index_back_one]) &&
	  (histo_ptr[i]>histo_ptr[index_forward_one]))
	{
	  num_peaks++;
	}
    }
  return num_peaks;
}
void make_morlet_wavelet(double frequency, // frequency of the wavelet
			 double wavelet_standard_deviation_t, // standard deviation of wavelet in time
			                                      // given as in sec for a 1Hz oscillation
			 int size,// size of the wavelet in data points
			 int sampling_rate, // in Herz
			 double* wavelet, // to put the wavelett
			 double position_in_ms) // position of the oscillation in the wavelet
                                             // position = 0, wavelet at beginning
{
  /* create a morlet wavelet with a given frequency
     w=e-(at^2) * cos(2*pi*fo*t)
     the standard deviation in time is set so that 2SD is 2 period long
  */
  double sd_t;
  double exp_1;
  double exp_2;
  double num_1;
  double den_1;
    
  sd_t= wavelet_standard_deviation_t/frequency; // should be about 2 periods, so st_t = 1/f
  //  A=pow(sd_t*sqrt(M_PI),-.5); // from Tallon-Baudry 1996
  double time_per_bin=(1/(double)sampling_rate);
  double start_time_sec=(0-position_in_ms)/1000; // to place the wavelet at right place
  double t;
  for (int i = 0; i < size;i++) 
    {
      t = start_time_sec+i*time_per_bin;
      num_1=pow(t,2);
      den_1=2*pow(sd_t,2);
      exp_1= exp(-(num_1/den_1)); // for the gaussian kernal 
      exp_2= cos(2*M_PI*frequency*t); // sine wave at right frequency
      wavelet[i]=exp_1*exp_2;
    }
  // normalize the wavelet so that the sum of absolute values = size
  double sum = 0;
  for (int i = 0 ; i < size;i++)
    {
      sum=sum+sqrt(wavelet[i]*wavelet[i]);
    }
  
  for (int i = 0 ; i < size;i++)
    {
      wavelet[i]=wavelet[i]/sum;
    }
}

bool make_moralet_wavelet_family(string prog_name,
				 int min_freq, // lowest frequency
				 int max_freq, // fastest frequency
				 double num_freq_per_Hz,
				 int size_of_wavelet,
				 int sampling_rate,
				 double wavelet_standard_deviation,
				 double* wavelet_family, // pointer to data
				 int size, // size of the family
				 bool for_fft) // rearrange the wavelet for fft-convolution or fft_correlation
{
  /* make a family of Moralet wavelets, one per frequency of interest */
  double* one_wavelet; // pointer to individual wavelet
  int number_of_frequencies=(int)((max_freq-min_freq+1)*num_freq_per_Hz);
  double f=min_freq;
  double t_ms=(double)size_of_wavelet/sampling_rate*1000/2; // have the wavelet in mid of window
  double* mod_wavelet=NULL;
  if (for_fft)
    {
      mod_wavelet=new double[size_of_wavelet];
    }
  // for all the frequency of interest
  for (int i = 0; i < number_of_frequencies;i++)
    {
      one_wavelet=wavelet_family+(size_of_wavelet*i);
      make_morlet_wavelet(f,wavelet_standard_deviation,size_of_wavelet,sampling_rate,one_wavelet,t_ms);
      if (for_fft)
	{
	  // rearrange the wavelet for fast fourier transform
	  for (int i = 0; i < size_of_wavelet/2;i++)
	    {// place the second half of wavelet at beginning
	      mod_wavelet[i]=one_wavelet[i+size_of_wavelet/2];
	      // place the first half of the function at the end
	      mod_wavelet[i+size_of_wavelet/2]=one_wavelet[i];
	    }
	  for (int i = 0; i < size_of_wavelet;i++)
	    {// copy back in original array
	      one_wavelet[i]=mod_wavelet[i];
	    }	  
	}
      // move to next frequency
      f=f+(1.0/num_freq_per_Hz);
    }
  if (for_fft)
    {
      delete[] mod_wavelet;
    }
  return true;
}
void autocorrelation_array(string prog_name,
			   int size_array,
			   double* data,
			   int size_auto,
			   double* autocorr,
			   int min_for_corr)
{
  /* make the autocorrelation of a vector 
   
   warning: this is slower than doing it after fft
  */
  int offset;
  double* shifted_data;
  double invalid=-2;
  shifted_data= new double[size_array];
  // loop for all posible shifts
  for(int i =0; i < size_auto; i++)
    {
      // not enough data points for correlation
      if (i<min_for_corr)
	{
	  autocorr[i]=invalid; // invalid value
	}
      if (size_auto-i<min_for_corr)
	{
	  autocorr[i]=invalid; // invalid value
	}
      // enough data points to do the correlation
      if (i>=min_for_corr&&size_auto-i>=min_for_corr)
	{
	  offset=0-size_array+i;
	  if (offset<0)
	   
	    { //shift backward and pad end with invalid
	      for (int j = 0 ; j < size_array+offset; j++)
		{
		  shifted_data[j]=data[j-offset];
		}
	      for (int j = size_array+offset; j < size_array; j++)
		{
		  shifted_data[j]=invalid;
		}
	    }
	  // shift forward the data
	  if (offset>=0)
	    {
	      for(int j = 0; j < offset; j++)
		{
		  shifted_data[j]=invalid;
		}
	      for (int j = offset; j < size_array;j++)
		{
		  shifted_data[j]=data[j-offset];
		}
	    }
	  /// do the correlation
	  autocorr[i]=correlation(prog_name, data,shifted_data,size_array, invalid);
	}
    }  
  delete[] shifted_data;
}
void gaussian_kernel(string prog_name,
		     double* kernel,
		     int size,
		     double standard_deviation)
{
  /* function to build a 1d gaussian kernel */
  if (size%2==0)
    {
      cerr << prog_name << " in gaussian_kernel, size should be an odd number to get a 0 bin\n";
      return;
    }
  if (standard_deviation<=0)
    {
      cerr << prog_name << " standard deviation for gaussian_kernel is <= 0\n";
      return;
    }
  int x;
  double part_1;
  double part_2;
  double num_part_2;
  double den_part_2;
  part_1=1.0/sqrt(2*M_PI*pow(standard_deviation,2)); // part 1 of equation do not change
  
  for (int i = 0; i < size; i++)
    {
      x=i-(size-1)/2; // distance from middle point
      num_part_2=pow(x,2);
      den_part_2=2*pow(standard_deviation,2);
      part_2= exp(-(num_part_2/den_part_2));
      kernel[i]=part_1*part_2;
    }
}
void gaussian_kernel(string prog_name,
		     double* kernel,
		     int x_size,
		     int y_size,
		     double standard_deviation)
{
  /*function to make a 2d gaussian kernel*/
  if (x_size%2==0)
    {
      cerr << prog_name << " in gaussian_kernel, x_size should be an odd number to get a 0 bin\n";
      cerr << "x_size:" << x_size << '\n'; 
      return;
    }
  if (y_size%2==0)
    {
      cerr << prog_name << " in gaussian_kernel, y_size should be an odd number to get a 0 bin\n";
      cerr << "x_size:" << y_size << '\n'; 
      return;
    }
  if (standard_deviation<=0)
    {
      cerr << prog_name << " standard deviation for gaussian_kernel is <= 0\n";
      return;
    }
  int x,y;
  double part_1;
  double part_2;
  double num_part_2;
  double den_part_2;
  part_1=1.0/(2*M_PI*pow(standard_deviation,2)); // should there be 2 pow?
  for (int i = 0; i < x_size; i++)
    {
      for (int j = 0; j < y_size; j++)
	{
	  x=i-(x_size-1)/2; // distance from middle point x
	  y=j-(y_size-1)/2; // distance from middle point y
	  num_part_2=pow(x,2)+pow(y,2);
	  den_part_2=2*pow(standard_deviation,2);
	  part_2= exp(-(num_part_2/den_part_2));
	  kernel[i*y_size+j]=part_1*part_2;
	}
    }
}

int random_gaussian(string prog_name, double mean, double sigma ,double* data, int num_data)
{
  /* 
     function to generate random data point from a gaussian function
     modified from the gls library sigma is standard deviation
  */
  if (sigma<=0)
    {
      cerr << prog_name <<": in function random_gaussian, sigma should be larger than 0\n";
      return -1; 
    }
  if (num_data<1)
    {
      cerr << prog_name <<": in function random_gaussian, num_data should be larger than 0\n";
      return -1; 
    }
  double x, y, r2;
  // arrays to store random numbers with a range from -1 to 1.
  unsigned int iseed = (unsigned int)time(NULL);
  srand (iseed);
  // give random values from -1 to 1 in random arrays
  for ( int i = 0; i < num_data; i++)
    {
      do
	{
	  /* choose x,y in uniform square (-1,-1) to (+1,+1) */
	  x = -1 + 2 * (((rand()/(double(RAND_MAX)+1))*2.0)-1);   // need uniform value with a range of 0 to 1
	  y = -1 + 2 * (((rand()/(double(RAND_MAX)+1))*2.0)-1);
	  /* see if it is in the unit circle */
	  r2 = x * x + y * y;
	}
      while (r2 > 1.0 || r2 == 0);
      data[i]=(sigma * y * sqrt (-2.0 * log (r2) / r2)) + mean;
    }
  return 0;
}

double complementary_error_function(double x)
{
  /* use to calcualted the p value of a z score
     see Wikipedia*/
  return 1.0-erf(x);
}
double z_score_to_probability(double z)
{
  // this returns a probability of a one-tailed test
  if (z<0)
    {
      return 0.5 * complementary_error_function(0-(z/sqrt(2)));
    }
  else
    {
      return 1.0-(0.5 * complementary_error_function(0-(z/sqrt(2))));
    }
}
double probability_to_z_score(double probability)
{
  double max_prob=0.5; // one side of the normal distribution
  if (probability<0 || probability>max_prob)
    {
      cerr << "function probability_to_z_score(probability)\n"
	   << "probability should be between 0 and " << max_prob << "\n"
	   << "probability given was " << probability << '\n';
      cerr << "0 returned\n";
      return 0.0;
    }
  // return the z score that has a prob =< probability
  double z=0;
  double prob=1;
  while (prob>probability)
    {
      prob=z_score_to_probability(z);
      z=z+0.001;
    }
  return z;
}

double fisher_transformation_r_to_z(double r)
{
  return (0.5)*log((1+r)/(1-r));
}
double fisher_transformation_z_to_r(double z)
{
  return (exp(2*z)-1) / (exp(2*z)+1);
}

double rank_sum(double* rank,  // array with rank in it, size = n_1+n_2
		int* group, // array with group in it (1 or 2)
		int n_1, // number of first group
		int n_2) // number of second group
{
  /* returns the W from a rank-sum test
     see  647 in Howell "Statistical Methods for Psychology 4th Ed. */
  int total_n=n_1+n_2;
  double w; // rank-sum
  w=0;
  // calculate the rank-sum for the smallest group
  if (n_1<=n_2)
    { // do rank-sum of group 1
      for (int i = 0 ; i < total_n; i++)
	{
	  if(group[i]==1)
	    {
	      w=w+rank[i];
	    }
	}
    }
  else
    { // do rank-sum of group 2
      for (int i = 0 ; i < total_n; i++)
	{
	  if(group[i]==2)
	    {
	      w=w+rank[i];
	    }
	}
    }
  return w;
}

void rank_array(double* data, double* rank, int n)
{
  //
  // rank the value that are in array
  //
  double min;
  double max;
  min=find_min(n,data);
  max=find_max(n,data);
  set_array_to_value (rank, n,-1);
  double max_value_assigned;
  double smallest;
  double current_rank=1;
  double sum_rank; // sum
  double assigned_rank; // mean
  int num_smallest_value=0;
  // loop until the last value that was given a rank is
  // the largest value in the array
  max_value_assigned=min-1; // make sure there is at least one loop
  while (max_value_assigned<max)
    {
      // loop to find the smallest value
      smallest=max+1;
      for(int i = 0; i < n; i++)
	{
	  // check if we found several values with the same smallest
	  if (data[i]> max_value_assigned && data[i]==smallest)
	    {
	      num_smallest_value++;
	    }
	  // check if we found a new smallest
	  if (data[i]> max_value_assigned && data[i]<smallest)
	    {
	      num_smallest_value=1;
	      smallest=data[i];
	    }
	}
      /// now calculate the rank for that smallest value
      sum_rank=0;
      for (int i = 0; i < num_smallest_value; i++)
	{
	  sum_rank=sum_rank+current_rank;
	  current_rank++;
	}
      assigned_rank=sum_rank/num_smallest_value;
      
      // set the rank of the smallest value
      for(int i = 0; i < n; i++)
	{
	  if (data[i]==smallest)
	    {
	      rank[i]=assigned_rank;
	    }
	}
      max_value_assigned=smallest;
    }
}

void confidence_intervals(double* dist, int n, double interval_probability, double increment, double& low_interval, double& high_interval)
{
  /* find the confidence intervals in a distribution of data
     interval_probability should be 0.95 to get the intervals in which 0.95 of the data are
   */
  double min;
  double max;
  int number_to_critical_value;
  int number_observed;
  
  min=find_min(n,dist);
  max=find_max(n,dist);
  number_to_critical_value=(n*(1-interval_probability)/2);
  if(number_to_critical_value<=0)
    {
      cerr << "imposible to calculate the confidence intervals\n";
      low_interval=-1;
      high_interval=-1;
      return;
    }

  // find the low interval
  min=min+increment;
  number_observed=0;
  while(min<=max&&number_observed<number_to_critical_value)
    {
      number_observed=0;
      for (int i = 0; i < n; i++)
	{
	  if(dist[i]<min)
	    {
	      number_observed++;
	    }
	}
      min=min+increment;
    }
  low_interval=min;
  
  // find the high interval
  max=max-increment;
  number_observed=0;
  while(max>=min&&number_observed<number_to_critical_value)
    {
      number_observed=0;
      for (int i = 0; i < n; i++)
	{
	  if(dist[i]>max)
	    {
	      number_observed++;
	    }
	}
      max=max-increment;
    }
  high_interval=max;
  return;
}
double probability_of_being_equal_or_larger(double* dist,
					    int n,
					    double critical_value)
{
  /*return the probability of beeing... acording to the distribution of 
    values in the dist array */
  double p=0;
  for(int i = 0; i < n;i++)
    {
      if (dist[i]>=critical_value)
	{
	  p++;
	}
    }
  return p/n;
}
double probability_of_being_equal_or_smaller(double* dist,
					     int n,
					     double critical_value)
{
  /*return the probability of beeing... acording to the distribution of 
    values in the dist array */
  double p=0;
  for(int i = 0; i < n;i++)
    {
      if (dist[i]<=critical_value)
	{
	  p++;
	}
    }
  return p/n;
}
int wilcoxon_matched_pairs_signed_rank_test(string prog_name,
					     double* data_1,
					     int n_1,
					     double* data_2,
					     int n_2,
					     double invalid,
					     double& res_w, // w value of test
					     double& res_w_prime,
					     int& res_n_1, // n without invalid data
					     int& res_n_2, // 
					     double& res_p_one_tailed,
					     double& res_p_two_tailed)
{
  double* difference;
  double* absolute_difference;
  double* all_rank;
  double sum_positive_rank;
  double sum_negative_rank;
  int total_n;
  int index;
  double T;
  int min_n_for_normal_approximation=50;
  double mean;
  double standard_error;
  double z;
  if (n_1!=n_2)
    {
      cerr << prog_name << ": n_1 should be equal to n_2 in wilcoxon_matched_pairs_signed_rank_test\n" ;
      return -1;
    }
  // calculate how many pairs have a difference that is not = 0
  total_n=0;
  for (int i = 0; i < n_1; i++)
    {
      if(data_1[i]-data_2[i]!=0&&data_1[i]!=invalid&&data_2[i]!=invalid)
	{
	  total_n++;
	}
    }
  //   calculate the absolute difference between pairs, when this is not equal to 0
  difference = new double [total_n];
  absolute_difference = new double[total_n];
  all_rank= new double[total_n];
  index=0;
  for (int i = 0; i < n_1; i++)
    {
      if(data_1[i]-data_2[i]!=0&&data_1[i]!=invalid&&data_2[i]!=invalid)
	{
	  difference[index]=data_1[i]-data_2[i];
	  absolute_difference[index]=sqrt(difference[index]*difference[index]);
	  index++;
	}
    }
  // rank the absolute differences between pairs
  rank_array(absolute_difference, all_rank, total_n);

  // get the sum of positive and negative rank
  sum_negative_rank=0;
  sum_positive_rank=0;
  for (int i = 0; i < total_n; i++)
    {
      if(difference[i]>0)
	{
	  sum_positive_rank=sum_positive_rank+all_rank[i];
	 }
       else
	 {
	   sum_negative_rank=sum_negative_rank+all_rank[i];
	 }
    }
  if(sum_positive_rank>sum_negative_rank)
    {
      T=sum_positive_rank;
      res_w=sum_positive_rank;
      res_w_prime=sum_negative_rank;
    }
  else
    {
      T=sum_negative_rank;
      res_w=sum_negative_rank;
      res_w_prime=sum_positive_rank;
    }
  res_n_1=total_n;
  res_n_2=total_n;
  
  if (total_n>min_n_for_normal_approximation)
    {
      mean=(total_n*(total_n+1))/4;
      standard_error=sqrt(total_n * (total_n+1) * (2*total_n+1) / 24);
      z=(T-mean)/standard_error;
      res_p_one_tailed=z_score_to_probability(z);
      res_p_two_tailed=res_p_one_tailed*2;
    }
  else
    {
      cerr << prog_name << ": wilcoxon_matched_pairs_signed_rank_test for n < " 
	   << min_n_for_normal_approximation <<  " has not been implemented yet\n";
      return -1;
    }
  delete[] difference;
  delete[] absolute_difference;
  delete[] all_rank;
  return 0;
}
					     
void wilcoxon_rank_sum_test(string prog_name,
			    double* data_1,
			    int n_1,
			    double* data_2,
			    int n_2,
			    double invalid,
			    double& res_w, // w value of test
			    double& res_w_prime,
			    int& res_n_1, // n without invalid data
			    int& res_n_2, // 
			    double& res_p_one_tailed,
			    double& res_p_two_tailed)
{
  /*
    Wilcoxon's Rank-Sum Test
    Based on 647 in Howell "Statistical Methods for Psychology 4th Ed.
    Null hypothesis: the two samples were drawn at random from identical populations
    The test is especially sensitive to population differences in central tendency.
    Interpretation of significance: two distributions had different central tendencies, but could
    be caused by other differences...
  */
  int total_n=0;
  res_n_1=0;
  res_n_2=0;
  int max_size=n_1+n_2;
  double* all_value;
  int* all_group;
  double* all_rank;
  int n_monte_carlo = 100000;
  int max_n_for_monte_carlo=25; // after that do gaussian approximation
  double* w_monte_carlo;
  double mean;
  double standard_error;
  double z;
  all_value = new double[max_size];
  all_group = new int [max_size];
  all_rank = new double [max_size];
  // find the number of valid data in each sample
  // make an array with all the data in it
  for (int i = 0; i < n_1; i++)
    {
      if (data_1[i]!=invalid)
	{
	  all_value[total_n]=data_1[i];
	  all_group[total_n]=1;
	  total_n++;
	  res_n_1++;
	}
    }
  for (int i = 0; i < n_2; i++)
    {
      if (data_2[i]!=invalid)
	{
	  all_value[total_n]=data_2[i];
	  all_group[total_n]=2;
	  total_n++;
	  res_n_2++;
	}
    }
  // rank the data from the two samples
  rank_array(all_value, all_rank, total_n);
  
  // do the rank-sum for the group with smallest n
  // in fact this is the w's at page 649
  res_w=rank_sum(all_rank,
		 all_group,
		 n_1, 
		 n_2);
  res_w_prime=n_1*(n_1+n_2+1)-res_w;
  
  //////////////////////////////////////////////
  /// find the p value for that rank-sum ///////
  //////////////////////////////////////////////
  if (n_1 < max_n_for_monte_carlo || n_2 < max_n_for_monte_carlo)
    { 
      // if the n is smaller than 25, do monte carlo      
      w_monte_carlo= new double[n_monte_carlo];
      for (int i = 0; i < n_monte_carlo; i++)
	{
	  // assign the group randomly
	  set_array_to_value (all_group,total_n,1); // set the first group
	  int num_set_2= 0;
	  int index;
	  while( num_set_2 < n_2)
	    {
	      // get a random index from 0 to total_n-1
	      index=rand()%total_n;
	      if (all_group[index]!=2)
		{
		  num_set_2++;
		  all_group[index]=2;
		}
	    }
	  // do the rank-sum for the group with smallest n, that is acutally the w_prime
	  if (res_w<=res_w_prime) // see page 650 top
	    {
	      w_monte_carlo[i]=rank_sum(all_rank,
					all_group,
					n_1, 
					n_2);
	    }
	  else
	    {
	      w_monte_carlo[i]=n_1*(n_1+n_2+1)-rank_sum(all_rank,
							all_group,
							n_1, 
							n_2);
	    }
	}
      if (res_w<=res_w_prime)
	{
	  res_p_one_tailed=probability_of_being_equal_or_smaller(w_monte_carlo,
								 n_monte_carlo,
								 res_w);
	}
      else
	{
	  res_p_one_tailed=probability_of_being_equal_or_smaller(w_monte_carlo,
								 n_monte_carlo,
								 res_w_prime);
	}
	  res_p_two_tailed=res_p_one_tailed*2;
      delete[] w_monte_carlo;
    }
  else
    {
      if (n_1<=n_2)
	{
	  mean=(n_1*(n_1+n_2+1))/2;
	}
      else
	{
	  mean=(n_2*(n_2+n_1+1))/2;
	}
      standard_error=sqrt((n_1*n_2*(n_1+n_2+1))/12);
      z=(res_w-mean)/standard_error;
      res_p_one_tailed=z_score_to_probability(z);
      res_p_two_tailed=res_p_one_tailed*2;
    }
  delete[] all_value;
  delete[] all_group;
  delete[] all_rank;
}
int comparison_function_double(const void *x, const void *y) 
{
  // function to use with qsort() to sort double
  double dx, dy;
  dx = *(double *)x;
  dy = *(double *)y;
  if (dx < dy) {
    return -1;
  } else if (dx > dy) {
    return +1;
  }
  return 0;
}

double heading_delta(double h1, double h2)
{ // h1 and h2 should be in degrees (0-360 range)
  double h; // difference in heading between h1 and h2

  if(h1<0)
    {
      cerr << "h1 should not be smaller than 0, in heading_delta()\n";
    }
  if(h1>360)
    {
      cerr << "h1 should not be larger than 360, in heading_delta()\n";
    }
  if(h2<0)
    {
      cerr << "h2 should not be smaller than 0, in heading_delta()\n";
    }
  if(h2>360)
    {
      cerr << "h2 should not be larger than 360, in heading_delta()\n";
    }

  if(h1>=h2)
    h=h1-h2;
  else
    h=h2-h1;
  if(h>180)
    h=360-h;

  if (h>360)
    cerr << "h is larger than 360, in heading_delta()\n";
  if (h<0)
    cerr << "h is smaller than 0, in heading_delta()\n";
  //cout << h1 << " " << h2 << " " << h << '\n';
  
  return h;
}

void linearize_circular_data(double* hd,double* hd_lin, int size, double invalid)
{
  double pre_angle=-1.0;
  int valid_num=0;

  // check that values are between 0 and 360
  for(int i = 0; i < size; i++)
    {
      if(hd[i]>360 || (hd[i]<0 && hd[i]!= -1.0))
	{
	  cerr << "invalid data point in linearize_circular_data: " << hd[i] << '\n';
	  cerr << "array not linearized\n";
	  return;
	}
    }


  hd_lin[0]=hd[0];
  for(int i = 1; i < size; i++)
    {
      if(hd[i]!=-1.0)
	{
	  if(valid_num==0) // first valid data point
	    {
	      hd_lin[i]=hd[i];
	      pre_angle=hd_lin[i];
	      valid_num++;
	    }
	  else // not first valid data point
	    {
	      hd_lin[i]=hd[i];
	      while(pre_angle-hd_lin[i]< -180)
		hd_lin[i]=hd_lin[i]-360;
	      while(pre_angle-hd_lin[i]>180)
		hd_lin[i]=hd_lin[i]+360;
	      pre_angle=hd_lin[i];
	      valid_num++;
	    }
	}
      else
	{
	  hd_lin[i]=-1.0;
	}
    }
}
void linear_interpolation_minus_one(double *data, int size)
{
  int index;
  int step_back;
  int step_forth;
  int total_steps;
  double pre=0;
  double post=0;
  double diff;
  for (int i = 0; i < size; i++)
    {
     
      if(data[i]==-1)
	{
	  pre=data[i];
	  post=data[i];
	  // find the previous valid if possible
	  index=i;
	  while(index>0&&data[index]==-1.0)
	    index--;
	  pre=data[index];
	  if(pre!=-1.0) // we found pre valid data
	    step_back=i-index;
	  else
	    step_back=0; // signals that no valid pre was found
	  	  
	  // find the next valid if possible
	  index=i;
	  while(index<size-1&&data[index]==-1.0)
	    index++;
	  post=data[index];
	  if(post!=-1.0) // we found post valid data
	    step_forth=index-i;
	  else
	    step_forth=0;
	  // no interpolation if
	  if(step_forth==0&&step_back==0)
	    data[i]=-1.0;
	  if(step_forth!=0&&step_back==0)
	    data[i]=post;
	  if(step_forth==0&&step_back!=0)
	    data[i]=pre;
	  // interpolation if
	  if(step_forth!=0&&step_back!=0)
	    {
	      diff=post-pre;
	      total_steps=step_forth+step_back;
	      if(diff==0)
		data[i]=pre;
	      else
		data[i]=pre+ (diff*((double)step_back/(double)total_steps));
	    }
	}
    }
}

double ss_distance_points_ellipse(double* x, double* y, int num_points, double a, double b, double rotation)
{
  // return the sum squared of the distance from the list of points to the ellipse defined by a and b and rotation
  // a and b are semi- major and minor axis of the ellipse
  // rotation is applied to the points instead of the ellipse for simplicity
  double ss = 0;
  double rotx,roty;
  double dist_ellipse;
  for (int i =0; i < num_points; i++)
    {
      // rotate the point
      rotate_point(x[i],y[i],rotation,rotx,roty);
      // calculate distance to ellipse
      dist_ellipse=distance_to_ellipse(rotx,roty,a,b);
      // add to sum squared
      ss=ss+(dist_ellipse*dist_ellipse);
    }
  return ss;
}
double distance_to_ellipse(double x,double y,double a,double b)
{
  /*function to calculate the distance of a point from an ellipse.
    The ellipse is centered at 0,0
    a is the semi-major axis (one half of major), x axis
    b is the semi-minor axis (one half of minor), y axis 
    x and y are the coordinate of the point
    find angle of the point from x axis
    for the ellipse and not a circle
  */
  double dist = 0;
  double xx,yy,xe,ye,angle,lengthx,lengthy;
  xx = sqrt(x*x);
  yy = sqrt(y*y);
  angle = atan((yy/b)/(xx/a));
  if(x<0&&y>=0)
    angle = M_PI - angle;
  if(x<0&&y<0)
    angle = angle + M_PI;
  if(x>=0&&y<0)
    angle = 2*M_PI - angle;
  // point on the ellipse at that angle
  xe = a*cos(angle);
  ye = b*sin(angle);
  // distance between the two points
  lengthx = xe-x;
  lengthy = ye-y;
  dist = sqrt(lengthx*lengthx + lengthy*lengthy);
  return dist;
}
void rotate_point(double x, double y, double rotation_radian, double& res_x, double& res_y)
{
  double xx,yy;
  double angle;
  double hypo;
  hypo=sqrt(x*x+y*y);
  xx=sqrt(x*x);
  yy=sqrt(y*y);
  angle = atan(yy/xx);
  if(x<0&&y>=0)
    angle = M_PI - angle;
  if(x<0&&y<0)
    angle = angle + M_PI;
  if(x>=0&&y<0)
    angle = 2*M_PI - angle;
  angle = angle + rotation_radian;
  res_x = hypo*cos(angle);
  res_y = hypo*sin(angle);
  return;
}
