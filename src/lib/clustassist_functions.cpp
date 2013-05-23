#include <string>
#include <iostream>
#include <math.h>
#include <assert.h>
#include "libelectro.h"
using namespace std;

void run_klustasist(int num_cells,
		    int num_pairs_print,
		    int* res, 
		    int* clu, 
		    int res_lines,
		    int** fet,
		    int fet_columns)
{
  if (num_pairs_print<=0)
    {
      return;
    }
  int* clu1;
  int* clu2;
  double* error;
  clu1=new int[num_pairs_print];
  clu2=new int[num_pairs_print];
  error= new double[num_pairs_print];

  // get the Lratio from K Harris
  klustasist(fet_columns,
	     num_cells+1, 
	     res_lines, 
	     clu,
	     fet,
	     clu1,
	     clu2,
	     error,
	     num_pairs_print);
  for (int i = 0; i < num_pairs_print; i++)
    {
      cout << clu1[i] << " " << clu2[i] << " " << error[i] << '\n';
    }
  delete [] clu1;
  delete [] clu2;
  delete [] error;
}
void set_to_false(int num_cells, bool* selected_clusters)
{
  for (int i = 0; i <num_cells; i++)
    {
      selected_clusters[i]=false;
    }
}
void select_artefact_clusters(int num_cells, 
			      int *res, 
			      int *clu, 
			      int res_lines, 
			      int res_sampling_rate, 
			      bool *selected_clusters,
			      double dirty_ratio,
			      int min_num_spikes,
			      double ms_per_bin,
			      int auto_window_size_ms)
{
  /// select the cluster for which the dirty_ratio is above
  /// that given as argument no 7 and for which there is more
  /// than min_num_spikes in the autocorrelation
  int *auto_histo;
  int *one_auto_histo; // ptr to one histo
  int num_bins_histo =(int)(auto_window_size_ms/ms_per_bin); // in one histo
  int auto_window_size_res=(int)(res_sampling_rate*auto_window_size_ms/1000);
  int auto_histo_size=num_bins_histo*num_cells; // for all hist
  int num_spikes_in_auto;
  double ratio; 
  auto_histo=new int[auto_histo_size];
  // for each cell
  for (int i = 0; i < num_cells; i++)
    {
      // make autocorrelation
      one_auto_histo=auto_histo+(num_bins_histo*i);
      autocorrelation(i+1,
		      clu,  
		      res, 
		      res_lines,
		      one_auto_histo, 
		      num_bins_histo,
		      auto_window_size_res); 
      // check how many spikes in auto
      num_spikes_in_auto = get_num_spikes_in_histo(num_bins_histo,one_auto_histo);
      // get the dirty ratio
      ratio=get_dirty_ratio_autocorrelation(num_bins_histo,
					    one_auto_histo,
					    ms_per_bin);
      if (ratio > dirty_ratio && num_spikes_in_auto > min_num_spikes)
	{
	  selected_clusters[i]=true;
	
	}
      else
	{
	 
	}
      cout << i+1 
	   << " dirty_ratio:" << ratio  
	   << " num_spk_in_auto:" << num_spikes_in_auto 
	   << " selected:" << selected_clusters[i] << '\n';
    }
  delete[] auto_histo;
}
void set_selected_clusters_to_zero(int num_cells,
				   int *clu,
				   int num_spikes,
				   bool *selected_clusters)
{
  for (int i = 0; i < num_cells; i++)
    {
      if (selected_clusters[i]==true)
	{
	  for (int j = 0 ; j < num_spikes; j++)
	    {
	      if (clu[j]==i+1)
		{
		  clu[j]=0;
		}
	    }
	}
    }
}
void print_selected_clusters(int num_cells,
			     bool* selected_clusters)
{
  for (int i = 0; i < num_cells ; i++)
    {
      if (selected_clusters[i]==true)
	{
	  cout << i+1 << '\n';
	}
    }
}

void remove_artefacts(int num_cells, 
		      int *res, 
		      int *clu, 
		      int num_spikes, 
		      int res_sampling_rate)
{
  /// main function to remove the artefacts 
  /// select clusters that have no refractory periods and set to clu_id = 0
  /// PARAMETERS FOR SELECTING DIRTY CLUSTERS ///
  double dirty_ratio=0.75; // ref_spikes/out_ref_spikes in autocorrelation
  int auto_window_size_ms=20; // from -10 to 10
  int min_num_spikes_in_auto=300; // only work on cluster with many spikes
  double ms_per_bin = 0.5;
  /// END OF PARAMETERS ///
  bool* selected_clusters = new bool [num_cells];
  set_to_false(num_cells,selected_clusters);
  select_artefact_clusters(num_cells,
			   res,
			   clu, 
			   num_spikes,
			   res_sampling_rate,
			   selected_clusters, 
			   dirty_ratio, // to be dirty, need dirty ratio larger
			   min_num_spikes_in_auto,
			   ms_per_bin,
			   auto_window_size_ms); // min_number_of_spikes in auto
  set_selected_clusters_to_zero(num_cells,
				clu,
				num_spikes,
				selected_clusters);
  delete[] selected_clusters;
}

int remove_empty_clusters(int& num_cells,
			   int* clu,
			   int num_spikes)
{
  int adjust = 0;
  int found;
  for (int i = 0; i < num_cells; i++)
    {
      found=0; // spikes for current cluster
      for (int j = 0; j < num_spikes; j++)
	{
	  if (clu[j] == i+1)
	    {
	      found++; // there are some spikes
	      clu[j] = clu[j] - adjust; // adjust clu id
	    }
	}
      if(found==0)
	{
	  adjust++; // move the next cluster down by one
	}
    }
  num_cells=num_cells-adjust;
  return  adjust; 
}


void change_clu_id(int num_cells,
		   int* old_clu_id,
		   int* new_clu_id,
		   int* clu,
		   int num_spikes)
{
  // this function change the clu id
  int* new_clu = new int [num_spikes];
  int j;
  for (int i = 0; i < num_cells; i++)
    {
      for (j = 0; j < num_spikes; j++)
	{
	  if (clu[j]==old_clu_id[i])
	    {
	      new_clu[j]=new_clu_id[i];
	    }
	}
    }
  for (j = 0; j < num_spikes; j++)
    {
      clu[j]=new_clu[j];
    }
  delete[] new_clu;
}
int get_num_selected(int num_cells, bool* selected_clusters)
{
  int tot= 0;
  for (int i = 0; i < num_cells; i++)
    {
      if (selected_clusters[i]==true)
	{tot++;}
    }
  return tot;
}


void merge_pairs(int* clu1,
		 int* clu2,
		 bool* to_merge,
		 int num_pairs,
		 int* clu,
		 int num_spikes)
{
  for (int i = 0; i < num_pairs; i++)
    {
      if (to_merge[i]==true)
	{
	  for (int j = 0; j < num_spikes; j++)
	    {
	      if(clu[j]==clu2[i])
		{clu[j]=clu1[i];}
	    }
	}
    }
}
void merge_pairs(int* clu1,
		 int* clu2,
		 int num_pairs,
		 int* clu,
		 int num_spikes)
{
  for (int i = 0; i < num_pairs; i++)
    {
      {
	for (int j = 0; j < num_spikes; j++)
	  {
	    if(clu[j]==clu2[i])
	      {clu[j]=clu1[i];}
	  }
      }
    }
}
void merge_pair(int clu_old,
		int clu_new,
		int* clu,
		int num_spikes)
{
  for (int i = 0; i < num_spikes; i++)
    {
      if(clu[i]==clu_old)
	{clu[i]=clu_new;}
    }
}

void swap_clusters(int clu1,
		   int clu2,
		   int* clu,
		   int num_spikes)
{
  for (int i = 0; i < num_spikes; i++)
    {
      if(clu[i]==clu1)
	{
	  clu[i]=clu2;
	}
      else if(clu[i]==clu2)
	{ clu[i]=clu1;}
    }
}

void sort_pairs(int num_pairs,
		int* clu1,
		int* clu2,
		double* data)
{
  int* new_clu1;
  int* new_clu2;
  double* new_data;
  double max_value;
  int index;
  max_value=find_max(num_pairs,data);
  new_clu1= new int [num_pairs];
  new_clu2= new int [num_pairs];
  new_data = new double [num_pairs];
  for (int i = 0 ; i < num_pairs; i++)
    {
      index=find_min_index(num_pairs,data);
      new_clu1[i]=clu1[index];
      new_clu2[i]=clu2[index];
      new_data[i]=data[index];
      data[index]=max_value+1; // so that it is never the min again
    }
  for (int i = 0 ; i < num_pairs; i++)
    {
      clu1[i] = new_clu1[i];
      clu2[i] = new_clu2[i];
      data[i] = new_data[i];
    }
  delete[] new_clu1;
  delete[] new_clu2;
  delete[] new_data;
}
void sort_selected_clusters(int num_cells,
			    bool* selected_clusters,
			    int* clu,
			    int num_spikes,
			    double* data) // for the sorting
		
{
  // assumes that clu_id ranges from 1 to num_cells
  int* new_clu = new int [num_cells]; // the new order including non-selected
  int* old_clu = new int [num_cells]; // the old order including non-selected
  /// only for selected clusters
  double* new_data; // data for selected clusters
  double* data_to_return;
  int* old_clu_selected; // old clu id of selected clusters
  int* new_clu_selected;
  int* old_clu_non_selected;
  int* new_clu_non_selected;
  
  double max_value;
  int index;
  int num_selected_clusters=0;
  int num_non_selected_clusters=0;
  
  for  (int i =0; i < num_cells; i++)
    {
      if (selected_clusters[i]==true)
	{
	  num_selected_clusters++;
	}
    }
  num_non_selected_clusters=num_cells-num_selected_clusters;
  new_data=new double[num_selected_clusters]; // data for selected clusters
  data_to_return=new double [num_selected_clusters];
  old_clu_selected=new int[num_selected_clusters]; 
  new_clu_selected= new int[num_selected_clusters];
  old_clu_non_selected=new int[num_non_selected_clusters];
  new_clu_non_selected=new int[num_non_selected_clusters];
  // fill the array with the data for the selected clusters
  num_selected_clusters=0;
  for  (int i =0; i < num_cells; i++)
    {
      if (selected_clusters[i]==true)
	{
	  new_data[num_selected_clusters]=data[i];
	  old_clu_selected[num_selected_clusters]=i+1;
	  num_selected_clusters++;
	}
  }
 // fill the array with the data for the non selected clusters
  num_non_selected_clusters=0;
  for  (int i =0; i < num_cells; i++)
    {
      if (selected_clusters[i]==false)
	{
	  old_clu_non_selected[num_non_selected_clusters]=i+1;
	  num_non_selected_clusters++;
	}
    }
  
  // order the selected clu based on the value in new_data array
  max_value=find_max(num_selected_clusters,new_data);
  for (int i=0; i < num_selected_clusters; i++)
    {
      index=find_min_index(num_selected_clusters,new_data);
      new_clu_selected[index]=i+1;
      new_data[index]=max_value+1; // so that it is never the min again
    }
     
  // put the non_selected clu after the selected clusters
  for (int i=0; i < num_non_selected_clusters; i++)
    {
      new_clu_non_selected[i]= i + num_selected_clusters + 1;
    }
  // put the new and old clu in the new_clu and old_clu array
  for (int i=0; i < num_cells; i++)
    {
      if (i < num_selected_clusters)
	{
	  old_clu[i] = old_clu_selected[i];
	  new_clu[i] = new_clu_selected[i];
	}
      else
	{
	  old_clu[i] = old_clu_non_selected[i-num_selected_clusters];
	  new_clu[i] = new_clu_non_selected[i-num_selected_clusters];
	}
    }
  change_clu_id(num_cells,
		old_clu,
		new_clu,
		clu,
		num_spikes);
  delete[] new_data;
  delete[] data_to_return;
  delete[] new_clu_selected;
  delete[] old_clu_selected;
  delete[] new_clu_non_selected;
  delete[] old_clu_non_selected;
  delete[] new_clu;
  delete[] old_clu;
}

int sort_clusters_on_auto_dirty_score(int num_cells,
				      int* clu,
				      int* res,
				      int num_spikes,
				      int res_sampling_rate,
				      double ms_per_bin,
				      int window_size_ms,
				      double max_auto_dirty_ratio, // for selection
				      int min_spikes_in_auto) // for selection
{
  // returns the number of selected clusters
  int *auto_histo; // store all the histograms
  int *one_auto_histo; // ptr to one histo
  int num_bins_histo =(int)(window_size_ms/ms_per_bin);
  int window_size_res=(int)(res_sampling_rate*window_size_ms/1000);
  int auto_histo_size=num_bins_histo*num_cells;
  int *num_spikes_in_histo;
  int num_selected_clusters;
  double* auto_dirty_ratio; 
  int* auto_num_spikes;
  bool* selected_clusters;
  auto_histo= new int [auto_histo_size];
  auto_num_spikes = new int [num_cells];
  auto_dirty_ratio=new double[num_cells];
  selected_clusters = new bool[num_cells];
  set_to_false(num_cells,selected_clusters);
  num_spikes_in_histo = new int[num_cells];
  for (int i = 0; i < num_cells; i++)
    {
      selected_clusters[i]=false;
    }

  // step 1, make the autocorrelation
  for (int i = 0; i < num_cells; i++)
    {
      one_auto_histo=auto_histo+(num_bins_histo*i);
      autocorrelation(i+1,
		      clu,  
		      res, 
		      num_spikes,
		      one_auto_histo, 
		      num_bins_histo,
		      window_size_res); 
    }
  // step 2, get the auto_dirty_ratio
  for (int i = 0; i < num_cells; i++)
    {
      one_auto_histo=auto_histo+(num_bins_histo*i);
      auto_dirty_ratio[i]=get_dirty_ratio_autocorrelation(num_bins_histo,
							  one_auto_histo,
							  ms_per_bin);
      num_spikes_in_histo[i]= get_num_spikes_in_histo(num_bins_histo, one_auto_histo); 

      cout << i+1 << " dirty:" << auto_dirty_ratio[i] << " num_spk_auto: " << num_spikes_in_histo[i] << '\n';
      if ((auto_dirty_ratio[i] <  max_auto_dirty_ratio) &&  
	  (num_spikes_in_histo[i] > min_spikes_in_auto))
	{
	  selected_clusters[i] = true;
	}
    }
  // step 3, sort based on auto_dirty_ratio, clean autocorrelation first
  num_selected_clusters=get_num_selected(num_cells,selected_clusters);
  sort_selected_clusters(num_cells,
			 selected_clusters,
			 clu,
			 num_spikes,
			 auto_dirty_ratio); // for the sorting
 

  print_selected_clusters(num_cells,
			  selected_clusters);

  delete[] auto_histo;
  delete[] auto_num_spikes;
  delete[] auto_dirty_ratio;
  delete[] selected_clusters;
  delete[] num_spikes_in_histo;
  return num_selected_clusters;
}

void delete_dirty_clusters_without_clean_cross(int& num_cells,
					       int* clu,
					       int* res,
					       int num_spikes,
					       int res_sampling_rate)
{
  /*******************************************************************
    function to delete dirty clusters that have no clean refractory
    periods with other clusters
    There is nothing to do with such clusters, so might as well join
    them automatically.
  ********************************************************************/
  ///// ALL THE PARAMETERS FOR DELETING DIRTY CLUSTERS ARE HERE /////
 
  // for auto and crosscorrelation histograms size when looking for refractory period
  double ms_per_bin = 0.5;
  int window_size_ms = 20;

  // to select the clusters to try to delete
  double max_auto_dirty_ratio=.40; // for a cluster to be selected
  int min_spikes_in_auto=15; // so that the autocorrelation is juged informative

  // for scores based on crosscorrelations
  int min_spikes_in_cross = 75;
  double min_cross_dirty_ratio = 0.50;
  int *cross_histo;
  int *auto_histo;
  int *one_cross_histo;
  int *one_auto_histo;
  int num_pairs;
  num_pairs=num_possible_pairs(num_cells);
  int* clu1;
  int* clu2;
  int num_bins_histo =(int)(window_size_ms/ms_per_bin);
  int window_size_res=(int)(res_sampling_rate*window_size_ms/1000);
  int cross_histo_size=num_bins_histo*num_pairs;
  int auto_histo_size=num_bins_histo*num_cells;
  double* cross_dirty_ratio;
  double* auto_dirty_ratio;
  int* cross_num_spikes;
  int* auto_num_spikes;
  bool* clu_that_will_be_deleted;
  int clu_id_to_merge_to=0;
  int num_merge;

  auto_histo = new int [auto_histo_size];
  cross_histo = new int [cross_histo_size];
  cross_num_spikes = new int [num_pairs];



  auto_num_spikes=new int[num_cells];
  cross_dirty_ratio=new double[num_pairs];
  auto_dirty_ratio=new double[num_cells];
  clu_that_will_be_deleted = new bool[num_cells];
  clu1 = new int[num_pairs];
  clu2 = new int[num_pairs];
  set_to_false(num_cells, clu_that_will_be_deleted);
  make_pairs(num_cells, clu1, clu2);
  cout << "Deleting dirty clusters; starting with " << num_cells << " clusters\n";
  // select dirty clusters based on autocorrelation
  for (int i = 0; i < num_cells; i++)
    {
      one_auto_histo=auto_histo+(num_bins_histo*i);
      autocorrelation(i+1,
		      clu,  
		      res, 
		      num_spikes,
		      one_auto_histo, 
		      num_bins_histo,
		      window_size_res); 
      auto_dirty_ratio[i]=get_dirty_ratio_autocorrelation(num_bins_histo,
							  one_auto_histo,
							  ms_per_bin);
      auto_num_spikes[i]= get_num_spikes_in_histo(num_bins_histo, one_auto_histo); 
      if ((auto_dirty_ratio[i] >  max_auto_dirty_ratio) &&  
	  (auto_num_spikes[i] > min_spikes_in_auto))
	{
	  clu_that_will_be_deleted[i] = true;
	}
    }

  // now make all crosscorrelations 
  for (int i = 0; i < num_pairs; i++)
    {
      one_cross_histo=cross_histo+(num_bins_histo*i);
      crosscorrelation(clu1[i], // cell of interest1
		       clu2[i], // cell of interest2
		       clu,  
		       res, 
		       num_spikes,
		       one_cross_histo, // pointer to one histogram
		       num_bins_histo, // histo_size
		       window_size_res); // size of the window_size in res value
      cross_dirty_ratio[i]=get_dirty_ratio_autocorrelation(num_bins_histo,
							   one_cross_histo,
							   ms_per_bin);
      cross_num_spikes[i]=get_num_spikes_in_histo(num_bins_histo,
						  one_cross_histo);
    }


  // check that the selected dirty clu do not have ref period with other cluster
  for (int i = 0; i < num_cells; i++)
    {
      if (clu_that_will_be_deleted[i] == true)
	{
	  for (int j = 0; j < num_pairs; j++)
	    {
	      if (clu1[j]==i+1 || clu2[j]==i+1)
		{
		  if((cross_dirty_ratio[j]< min_cross_dirty_ratio) &&
		     (cross_num_spikes[j] > min_spikes_in_cross ))
		    {
		      clu_that_will_be_deleted[i] = false; 
		    }
		  
		}
	    }
	  
	}
    }

  /// find the noise cluster with largest cluid
  for (int i = 0; i < num_cells; i++)
    {
      if (clu_that_will_be_deleted[i] == true)
	{
	  clu_id_to_merge_to = i+1;
	}
    }

  // then make pairs to join all noise cluster to 1 cluster
  num_merge=0;
  for (int i = 0; i < num_cells; i++)
    {
      if (clu_that_will_be_deleted[i] == true && i+1 != clu_id_to_merge_to)
	{
	  clu1[num_merge]=clu_id_to_merge_to;
	  clu2[num_merge]=i+1;
	  num_merge++;
	}
    }
  for (int i = 0; i < num_merge; i++)
    {
      cout << clu1[i] << " " << clu2[i] << '\n';
    }
  
  if (num_merge>0)
    {
      merge_pairs(clu1,
		  clu2,
		  num_merge,
		  clu,
		  num_spikes);
    }
  // move the noise cluster to clu 1
  swap_clusters(1,
		clu_id_to_merge_to,
		clu,
		num_spikes);
 
  num_cells=num_cells-remove_empty_clusters(num_cells,
					    clu,
					    num_spikes);
  
  cout << num_cells << " clusters after deleting\n";
  
  delete[] clu1;
  delete[] clu2;
  delete[] auto_histo;
  delete[] cross_histo;
  delete[] cross_num_spikes;
  delete[] auto_num_spikes;
  delete[] cross_dirty_ratio;
  delete[] auto_dirty_ratio;
  delete[] clu_that_will_be_deleted;
}
					      

double get_difference_autocorrelation(int num_bins_histo,
				      int* one_auto_histo1,
				      int* one_auto_histo2)
{
  // return 1 if the shape of the two autocorrelation is opposite;
  // the number of spikes in each should not affect that as it is normalized to max bin
  
  int max1 = 0;
  int max2 = 0;
  double relative1; 
  double relative2;
  double difference;
  double score=0;
  max1=find_max(num_bins_histo,one_auto_histo1);
  max2=find_max(num_bins_histo,one_auto_histo2);
  if (max1==0||max2==0)
    {
      return -1;
    }
  
  for (int i = 0; i < num_bins_histo; i++)
    {
      relative1=one_auto_histo1[i]/(double)max1;
      relative2=one_auto_histo2[i]/(double)max2;
      difference=sqrt((relative1-relative2)*(relative1-relative2));
      score=score+(difference/num_bins_histo);
    }
  return score;
}
bool join_clusters_cross_auto_scores(int  & num_cells,
				     int* clu,
				     int* res,
				     int num_spikes,
				     int res_sampling_rate,
				     double ms_per_bin,
				     int window_size_ms,
				     double min_spikes_in_cross_only_factor,
				     double max_pair_dirty_ratio_only_factor,
				     double compare_auto_ms_per_bin,
				     double compare_auto_window_size_ms,
				     double max_diff_autocorrelation_differentce_score,
				     int min_spikes_in_auto_main_factor)
				     
{
  int *cross_histo;
  int *auto_histo;
  int *one_cross_histo;
  int *one_auto_histo1;
  int *one_auto_histo2;
  int num_pairs;
  num_pairs=num_possible_pairs(num_cells);
  int num_bins_histo =(int)(window_size_ms/ms_per_bin);
  int num_bins_histo_auto_compare=(int)(compare_auto_window_size_ms/compare_auto_ms_per_bin);
  int window_size_res=(int)(res_sampling_rate*window_size_ms/1000);
  int window_size_res_auto_compare=(int)(res_sampling_rate*compare_auto_window_size_ms/1000);
  int cross_histo_size=num_bins_histo*num_pairs;
  int auto_histo_size=num_bins_histo_auto_compare*num_cells;
  double* cross_dirty_ratio;
  int* cross_num_spikes;
  double* auto_difference_score;
  int* auto1_num_spikes;
  int* auto2_num_spikes;
  bool* pair_pass_criterion;
  bool* clu_that_will_change;
  bool has_merged = false; // if the function managed to join clusters
  bool merge_on_last_run = false;
  int* clu1;
  int* clu2;
  auto_histo = new int [auto_histo_size];
  cross_histo = new int [cross_histo_size];
  cross_num_spikes = new int [num_pairs];
  auto_difference_score=new double[num_pairs];
  cross_dirty_ratio=new double[num_pairs];
  pair_pass_criterion = new bool[num_pairs];
  clu_that_will_change = new bool[num_cells];
  auto1_num_spikes = new int [num_pairs];
  auto2_num_spikes = new int [num_pairs];
  clu1 = new int[num_pairs];
  clu2 = new int[num_pairs];
  make_pairs(num_cells,clu1,clu2);
  merge_on_last_run = true;
  while(merge_on_last_run==true)
    {
      merge_on_last_run=false;
      set_to_false(num_pairs,pair_pass_criterion);
      set_to_false(num_cells,clu_that_will_change);
      for (int i = 0; i < num_pairs; i++)
	{
	  if ((clu_that_will_change[clu1[i]-1] == false) &&
	      (clu_that_will_change[clu2[i]-1] == false))
	    {
	      one_cross_histo=cross_histo+(num_bins_histo*i);
	      crosscorrelation(clu1[i],
			       clu2[i],
			       clu,  
			       res, 
			       num_spikes,
			       one_cross_histo, // pointer to one histogram
			       num_bins_histo, // histo_size
			       window_size_res); // size of the window_size in res value
	      cross_num_spikes[i]=get_num_spikes_in_histo(num_bins_histo,
							  one_cross_histo);
	      cross_dirty_ratio[i]=get_dirty_ratio_autocorrelation(num_bins_histo,
								   one_cross_histo,
								   ms_per_bin);
	      if ((cross_dirty_ratio[i] < max_pair_dirty_ratio_only_factor) &&
		  (cross_dirty_ratio[i] != -1) &&
		  (cross_num_spikes[i] > min_spikes_in_cross_only_factor))
		{
		  one_auto_histo1=auto_histo+(num_bins_histo_auto_compare*(clu1[i]-1));
		  one_auto_histo2=auto_histo+(num_bins_histo_auto_compare*(clu2[i]-1));
		  autocorrelation(clu1[i],
				  clu,  
				  res, 
				  num_spikes,
				  one_auto_histo1, 
				  num_bins_histo_auto_compare,
				  window_size_res_auto_compare); 
		  auto1_num_spikes[i]=
		    get_num_spikes_in_histo(num_bins_histo_auto_compare, one_auto_histo1);
		  autocorrelation(clu2[i],
				  clu,  
				  res, 
				  num_spikes,
				  one_auto_histo2, 
				  num_bins_histo_auto_compare,
				  window_size_res_auto_compare); 
		  auto2_num_spikes[i]=
		    get_num_spikes_in_histo(num_bins_histo_auto_compare, one_auto_histo2);
		  auto_difference_score[i]=
		    get_difference_autocorrelation(num_bins_histo_auto_compare,
						   one_auto_histo1,
						   one_auto_histo2);
		  if((auto_difference_score[i] < max_diff_autocorrelation_differentce_score)&&
		     (auto_difference_score[i] != -1) &&
		     (auto1_num_spikes[i]> min_spikes_in_auto_main_factor) &&
		     (auto2_num_spikes[i]> min_spikes_in_auto_main_factor))

		    {
		      cout << clu1[i] << " " << clu2[i]
			   << " cross_dirty_ratio: " << cross_dirty_ratio[i] 
			   << " cross_num_spikes: " << cross_num_spikes[i]  
			   << " auto_difference_score: " << auto_difference_score[i]
			   << " auto1_num_spikes: " << auto1_num_spikes[i] 
			   << " auto2_num_spikes: " << auto2_num_spikes[i]
			   << " merging\n";
		      clu_that_will_change[clu1[i]-1]=true;
		      clu_that_will_change[clu2[i]-1]=true;
		      pair_pass_criterion[i]=true;
		      merge_on_last_run=true;
		    }
		}
	    }
	}
      if(merge_on_last_run==true)
	{
	  merge_pairs(clu1,
		      clu2,
		      pair_pass_criterion,
		      num_pairs,
		      clu,
		      num_spikes);
	  has_merged=true;
	}
      num_cells=num_cells-remove_empty_clusters(num_cells,clu,num_spikes);
      num_pairs=num_possible_pairs(num_cells);
      cout << "now " << num_cells << " cells \n";
    }
  delete[] auto_histo;
  delete[] cross_histo;
  delete[] cross_num_spikes;
  delete[] auto_difference_score;
  delete[] cross_dirty_ratio;
  delete[] pair_pass_criterion;
  delete[] clu_that_will_change;
  delete[] clu1;
  delete[] clu2;

  delete[] auto1_num_spikes;
  delete[] auto2_num_spikes;

  return has_merged;
}
bool join_clusters_fet_and_cross_scores(int & num_cells,
					int* clu,
					int* res,
					int num_spikes,
					int** fet,
					int fet_columns,
					int res_sampling_rate,
					double ms_per_bin,
					int window_size_ms,
					double min_error_main_factor,
					double min_spikes_in_cross_second_factor,
					double max_pair_dirty_ratio_second_factor)
{
  int *cross_histo;
  int *one_cross_histo;
  int num_pairs;
  num_pairs=num_possible_pairs(num_cells);
  int num_bins_histo =(int)(window_size_ms/ms_per_bin);
  int window_size_res=(int)(res_sampling_rate*window_size_ms/1000);
  int cross_histo_size=num_bins_histo*num_pairs;  
  double* auto_dirty_ratio; 
  double* cross_dirty_ratio;
  int* cross_num_spikes;
  bool* pair_pass_criterion;
  bool* clu_that_will_change;
  bool has_merged = false; // if the function managed to join clusters
  bool merge_on_last_run = false;
  int* clu1;
  int* clu2;
  double* error;
  
  cross_histo = new int [cross_histo_size];
  cross_num_spikes = new int [num_pairs];
  auto_dirty_ratio=new double[num_cells];
  cross_dirty_ratio=new double[num_pairs];
  pair_pass_criterion = new bool[num_pairs];
  clu_that_will_change = new bool[num_cells];
  clu1 = new int[num_pairs];
  clu2 = new int[num_pairs];
  error = new double[num_pairs];
    
  merge_on_last_run = true;
  while(merge_on_last_run==true)
    {
      merge_on_last_run=false;
      set_to_false(num_pairs,pair_pass_criterion);
      set_to_false(num_cells,clu_that_will_change);
      klustasist(fet_columns,
		 num_cells,// should be num_cells+1 
		 num_spikes, 
		 clu ,
		 fet,
		 clu1,
		 clu2,
		 error,
		 num_pairs);
      for (int i = 0; i < num_pairs; i++)
	{
	  if (error[i] > min_error_main_factor)
	    {
	      // check if there is a dirty crosscorreleation to stop the join
	      one_cross_histo=cross_histo+(num_bins_histo*i);
	      crosscorrelation(clu1[i], // cell of interest1
			       clu2[i], // cell of interest2
			       clu,  
			       res, 
			       num_spikes,
			       one_cross_histo, // pointer to one histogram
			       num_bins_histo, // histo_size
			       window_size_res); // size of the window_size in res value
	      cross_dirty_ratio[i]=get_dirty_ratio_autocorrelation(num_bins_histo,
								   one_cross_histo,
								   ms_per_bin);
	      cross_num_spikes[i]=get_num_spikes_in_histo(num_bins_histo,
							  one_cross_histo);
	      assert(clu1[i]-1<num_cells);
	      assert(clu2[i]-1<num_cells);
	      if ((cross_dirty_ratio[i]< max_pair_dirty_ratio_second_factor) &&
		  (cross_num_spikes[i] > min_spikes_in_cross_second_factor) &&
		  (clu_that_will_change[clu1[i]-1] == false) &&
		  (clu_that_will_change[clu2[i]-1] == false))
		{
		  cout << clu1[i] << " " << clu2[i]
		       << " cross_dirty_ratio: " << cross_dirty_ratio[i]
		       << " cross_num_spikes: "  << cross_num_spikes[i] 
		       << " fet_error: " << error[i] << " merged\n";
		  
	
		  clu_that_will_change[clu1[i]-1]=true;
		  clu_that_will_change[clu2[i]-1]=true;
		  pair_pass_criterion[i]=true;
		  merge_on_last_run=true;
		}
	    }
	  else
	    {
	      i = num_pairs; // to exit the loop, since the pairs are ordered according to error
	    }
	}
      if(merge_on_last_run==true)
	{
	  merge_pairs(clu1,
		      clu2,
		      pair_pass_criterion,
		      num_pairs,
		      clu,
		      num_spikes);
	  has_merged=true;
	}
      
      num_cells=num_cells-remove_empty_clusters(num_cells,clu,num_spikes);
      num_pairs=num_possible_pairs(num_cells);
      cout << "now " << num_cells << " cells \n";
    }

  
  delete[] clu_that_will_change;
  delete[] cross_histo;
  delete[] cross_num_spikes;
  delete[] auto_dirty_ratio;
  delete[] cross_dirty_ratio;
  delete[] pair_pass_criterion;
  delete[] clu1;
  delete[] clu2;
  delete[] error;
  return has_merged;
}
bool join_clusters_only_fet_score(int & num_cells,
				  int *clu,
				  int num_spikes,
				  int **fet,
				  int fet_columns,
				  double min_error)
{
  int num_pairs;
  int* clu1;
  int* clu2;
  double* error;
  bool* pair_pass_criterion;
  bool* clu_that_will_change;
  bool has_merged = false; // if the function managed to join clusters
  bool merge_on_last_run = false;
  num_pairs=num_possible_pairs(num_cells);
  clu1 = new int[num_pairs];
  clu2 = new int[num_pairs];
  error = new double[num_pairs];
  pair_pass_criterion = new bool [num_pairs];
  clu_that_will_change = new bool [num_cells];
  // loop until cannot merge
  merge_on_last_run=true;
  while(merge_on_last_run==true)
    {
      merge_on_last_run=false;
      set_to_false(num_pairs,pair_pass_criterion);
      set_to_false(num_cells,clu_that_will_change);
      klustasist(fet_columns,
		 num_cells, 
		 num_spikes, 
		 clu ,
		 fet,
		 clu1,
		 clu2,
		 error,
		 num_pairs);
      for(int i = 0; i < num_pairs; i++)
	{
	
	  // check for criterion
	  //	  cout << clu1[i] << " " << clu2[i] << " fet_error: " << error[i] << "\n";
	  if((error[i] > min_error) && 
	     (clu_that_will_change[clu1[i]-1]== false) &&
	     (clu_that_will_change[clu2[i]-1]==false))
	    {
	      pair_pass_criterion[i]=true;
	      clu_that_will_change[clu1[i]-1]=true;
	      clu_that_will_change[clu2[i]-1]=true;
	      merge_on_last_run=true;
	      cout << clu1[i] << " " << clu2[i] 
		   << " fet_error: " << error[i] << " merged\n";
	    }
	}
      if(merge_on_last_run==true)
	{
	  merge_pairs(clu1,
		      clu2,
		      pair_pass_criterion,
		      num_pairs,
		      clu,
		      num_spikes);
	  has_merged=true;
	}
      
      num_cells=num_cells-remove_empty_clusters(num_cells,clu,num_spikes);
      num_pairs=num_possible_pairs(num_cells);
      cout << "now " << num_cells << " cells \n";
    }
  delete[] clu1;
  delete[] clu2;
  delete[] error;
  delete[] pair_pass_criterion;
  delete[] clu_that_will_change;
  return has_merged;
}


void  join_clusters_with_clean_auto(int& num_cells,
				    int *res,
				    int *clu,
				    int num_spikes,
				    int **fet,
				    int fet_columns,
				    int res_sampling_rate)
{
  /**************************************************************************************
    function that tries to join clean clusters
    
    there will be many ways to join relatively clean clusters
           1 based on very high klustasist score
           2 based on high klustasist score, and no dirty cross
           3 based on very clear common refractory period and similar autocorrelation shape
           
    the function loop through these possibilities until no more clusters can be join
  ****************************************************************************************/
  ///// ALL THE PARAMETERS FOR MERGING CLUSTERS ARE HERE /////
 
  // for auto and crosscorrelation histograms size when looking for refractory period
  double ms_per_bin = 0.5;
  int window_size_ms = 20;

  // to select the clusters to try to merge, do not select when very dirty
  double max_auto_dirty_ratio=.40; // for a cluster to be selected
  int min_spikes_in_auto=30; // so that the autocorrelation is juged informative

  
  double min_error_only_factor = 0.40; // when merging on klustasist error score only
  double min_error_main_factor = 0.20; // when merging on crosscorr and fet scores
  
  // for scores based on crosscorrelations
  int min_spikes_in_cross_only_factor = 75;
  int min_spikes_in_cross_second_factor = 30;
  double max_pair_dirty_ratio_only_factor = 0.05;
  double max_pair_dirty_ratio_second_factor = 0.2;

  // for similarity between the two autocorrelations, seperate bursty and non-bursty cells
  double compare_auto_ms_per_bin = 2;
  double compare_auto_window_size_ms = 48;
  double max_diff_autocorrelation_differentce_score=0.15; // below that they are really simillar
  int min_spikes_in_auto_main_factor=30;

  ///// END OF THE PARAMETERS FOR MERGING CLUSTERS ///////////  
  int num_selected_clusters;
  bool was_merged; // if at least two clusters were merged
  
  // sort clusters on dirty score and give them lower clu id
  // get the number of clean clusters
  remove_empty_clusters(num_cells,clu,num_spikes);
  num_selected_clusters=sort_clusters_on_auto_dirty_score(num_cells,
							  clu,
							  res,
							  num_spikes,
							  res_sampling_rate,
							  ms_per_bin,
							  window_size_ms,
							  max_auto_dirty_ratio,
							  min_spikes_in_auto);
  
  
 


  ////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////
  /////////  loop to merge the selected clusters     /////////
  ////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////
  was_merged=true;
  while(was_merged==true)
    {
      was_merged=false;
      cout << "calling join_clusters_only_fet_score() with " << num_selected_clusters << " clusters\n";
      if(join_clusters_only_fet_score(num_selected_clusters,
				      clu,
				      num_spikes,
				      fet,
				      fet_columns,
				      min_error_only_factor))
	{
	  was_merged=true;
	}
      cout << "calling join_clusters_fet_and_cross_scores() with " << num_selected_clusters << " clusters\n";
      if(join_clusters_fet_and_cross_scores(num_selected_clusters,
					    clu,
					    res,
					    num_spikes,
					    fet,
					    fet_columns,
					    res_sampling_rate,
					    ms_per_bin,
					    window_size_ms,
					    min_error_main_factor,
					    min_spikes_in_cross_second_factor,
					    max_pair_dirty_ratio_second_factor))
	{
	  was_merged=true;
	}
      cout << "join_clusters_cross_auto_scores() with " << num_selected_clusters << " clusters\n";
      if(join_clusters_cross_auto_scores(num_selected_clusters,
					 clu,
					 res,
					 num_spikes,
					 res_sampling_rate,
					 ms_per_bin,
					 window_size_ms,
					 min_spikes_in_cross_only_factor,
					 max_pair_dirty_ratio_only_factor,
					 compare_auto_ms_per_bin,
					 compare_auto_window_size_ms,
					 max_diff_autocorrelation_differentce_score,
					 min_spikes_in_auto_main_factor))
	{
	  was_merged=true;
	}
    }
  remove_empty_clusters(num_cells,
			clu,
			num_spikes);
  sort_clusters_on_auto_dirty_score(num_cells,
				    clu,
				    res,
				    num_spikes,
				    res_sampling_rate,
				    ms_per_bin,
				    window_size_ms,
				    max_auto_dirty_ratio,
				    min_spikes_in_auto);
}

void join_clusters_with_empty_auto_but_good_crosscorrelation(int& num_cells,
							     int *clu, 
							     int *res,
							     int num_spikes,
							     int res_sampling_rate)
{
  // function that join clusters with few spikes in their autocorrelation (but clean) to clusters for 
  // which they have a very clear crosscorrelation
  // for auto and crosscorrelation histograms size when looking for refractory period
  double ms_per_bin = 0.5;
  int window_size_ms = 20;

  // to select the clusters to try to merge, do not select when very dirty
  double max_auto_dirty_ratio=.15; // for a cluster to be selected
  int max_spikes_in_auto=30; // 

  // for scores based on crosscorrelations
  int min_spikes_in_cross_only_factor = 60;
  double max_cross_dirty_ratio=.15;
  bool to_merge;
  double lowest_cross_dirty_ratio; // lowest crosscorrellation score 
  int clu_index_lowest; // cluster with the lowest score of crosscorrelation

  int *cross_histo;
  int *auto_histo;
  int *one_cross_histo;
  int *one_auto_histo;
  int num_pairs;
  num_pairs=num_cells;
  int num_bins_histo =(int)(window_size_ms/ms_per_bin);
  int window_size_res=(int)(res_sampling_rate*window_size_ms/1000);
  int cross_histo_size=num_bins_histo*num_pairs;
  int auto_histo_size=num_bins_histo*num_cells;
  double* cross_dirty_ratio;
  double* auto_dirty_ratio;
  int* cross_num_spikes;
  int* auto_num_spikes;
  
  auto_histo = new int [auto_histo_size];
  cross_histo = new int [cross_histo_size];
  cross_num_spikes = new int [num_pairs];
  auto_num_spikes=new int[num_cells];
  cross_dirty_ratio=new double[num_pairs];
  auto_dirty_ratio=new double[num_cells];
  for (int i = 0; i < num_cells; i++)
    {
      one_auto_histo=auto_histo+(num_bins_histo*i);
      autocorrelation(i+1,
		      clu,  
		      res, 
		      num_spikes,
		      one_auto_histo, 
		      num_bins_histo,
		      window_size_res); 
      auto_dirty_ratio[i]=get_dirty_ratio_autocorrelation(num_bins_histo,
							  one_auto_histo,
							  ms_per_bin);
      auto_num_spikes[i]= get_num_spikes_in_histo(num_bins_histo, one_auto_histo); 
      if ((auto_dirty_ratio[i] <  max_auto_dirty_ratio) &&
	  (auto_num_spikes[i] < max_spikes_in_auto))
	{
	  // make the crosscorrelations for this cluster
	  for (int j = 0; j < num_pairs; j++)
	    {  
	      one_cross_histo=cross_histo+(num_bins_histo*j);
	      crosscorrelation(i+1, // cell of interest1
			       j+1, // cell of interest2
			       clu,  
			       res, 
			       num_spikes,
			       one_cross_histo, // pointer to one histogram
			       num_bins_histo, // histo_size
			       window_size_res); // size of the window_size in res value
	      cross_dirty_ratio[j]=get_dirty_ratio_autocorrelation(num_bins_histo,
								   one_cross_histo,
								   ms_per_bin);
	      cross_num_spikes[j]=get_num_spikes_in_histo(num_bins_histo,
							  one_cross_histo);
	    }
	  // find the best crosscorrelation for this cluster
	  lowest_cross_dirty_ratio=1; // lowest crosscorrellation score 
	  clu_index_lowest=0;
	  to_merge=false;
	  for (int j = 0; j < num_pairs; j++)
	    {
	      if ((cross_dirty_ratio[j] < max_cross_dirty_ratio) &&
		  (cross_num_spikes[j]  > min_spikes_in_cross_only_factor)&&
		  (cross_dirty_ratio[j] < lowest_cross_dirty_ratio))
		{
		  cerr << i+1 << " " << j+1 << " cross_ratio:" << cross_dirty_ratio[j] << " cross_spk:" << cross_num_spikes[j] << '\n';
		  lowest_cross_dirty_ratio=cross_dirty_ratio[j];
		  clu_index_lowest=j;
		  to_merge=true;
		}
	    }
	  if (to_merge==true)
	    {
	      merge_pair(i+1,
			 clu_index_lowest+1,
			 clu,
			 num_spikes);
	    }
	}
    }
  remove_empty_clusters(num_cells,
			clu,
			num_spikes);
  delete [] auto_histo ;
  delete [] cross_histo ;
  delete [] cross_num_spikes ;
  delete [] auto_num_spikes ;
  delete [] cross_dirty_ratio ;
  delete [] auto_dirty_ratio ;
}
void delete_clusters_with_empty_auto_and_noisy(int & num_cells,
					       int *clu, 
					       int *res,
					       int num_spikes,
					       int res_sampling_rate)
{
  
  // function that delete clusters with few spikes in their autocorrelation 
  // and but spikes in their refractory period
  double ms_per_bin = 0.5;
  int window_size_ms = 20;
  // to select the clusters to try to merge, do not select when very dirty
  double max_auto_dirty_ratio=.30; // for a cluster to be selected
  int max_spikes_in_auto=30; // 
  bool  *clu_that_will_be_deleted;
  int *auto_histo;
  int *one_auto_histo;
  int num_bins_histo =(int)(window_size_ms/ms_per_bin);
  int window_size_res=(int)(res_sampling_rate*window_size_ms/1000);
  int auto_histo_size=num_bins_histo*num_cells;
  double* auto_dirty_ratio;
  int* auto_num_spikes;
  int clu_id_to_merge_to=0;
  int num_merge;
  int* clu1;
  int* clu2;
  auto_histo = new int [auto_histo_size];
  auto_num_spikes=new int[num_cells];
  auto_dirty_ratio=new double[num_cells];
  clu_that_will_be_deleted = new bool [num_cells];
  clu1 = new int [num_cells];
  clu2 = new int [num_cells];
  set_to_false(num_cells,clu_that_will_be_deleted);
  cout << "Deleting dirty clusters with few spikes; starting with " << num_cells << " clusters\n";
  // select dirty clusters based on autocorrelation
  for (int i = 0; i < num_cells; i++)
    {
      one_auto_histo=auto_histo+(num_bins_histo*i);
      autocorrelation(i+1,
		      clu,  
		      res, 
		      num_spikes,
		      one_auto_histo, 
		      num_bins_histo,
		      window_size_res); 
      auto_dirty_ratio[i]=get_dirty_ratio_autocorrelation(num_bins_histo,
							  one_auto_histo,
							  ms_per_bin);
      auto_num_spikes[i]= get_num_spikes_in_histo(num_bins_histo, one_auto_histo); 
  
      if ((auto_dirty_ratio[i] >  max_auto_dirty_ratio) &&  
	  (auto_num_spikes[i] < max_spikes_in_auto))
	{
	  cout << i+1 << " num_spk in auto:" <<  auto_num_spikes[i] << " dirty:" << auto_dirty_ratio[i] << " to delete\n";
	  clu_that_will_be_deleted[i] = true;
	}
    }

  /// find the noise cluster with largest cluid
  for (int i = 0; i < num_cells; i++)
    {
      if (clu_that_will_be_deleted[i] == true)
	{
	  clu_id_to_merge_to = i+1;
	}
    }

  // then make pairs to join all noise cluster to 1 cluster
  num_merge=0;
  for (int i = 0; i < num_cells; i++)
    {
      if (clu_that_will_be_deleted[i] == true && i+1 != clu_id_to_merge_to)
	{
	  clu1[num_merge]=clu_id_to_merge_to;
	  clu2[num_merge]=i+1;
	  num_merge++;
	}
    }
  for (int i = 0; i < num_merge; i++)
    {
      cout << "Merging " <<  clu1[i] << " " << clu2[i] << '\n';
    }
  
  if (num_merge>0)
    {
      merge_pairs(clu1,
		  clu2,
		  num_merge,
		  clu,
		  num_spikes);
    }
  // move the noise cluster to clu 1
  swap_clusters(1,
		clu_id_to_merge_to,
		clu,
		num_spikes);
 
  num_cells=num_cells-remove_empty_clusters(num_cells,
					    clu,
					    num_spikes);
  
  cout << num_cells << " clusters after deleting\n";
  delete[] clu1;
  delete[] clu2;
  delete[] auto_histo;
  delete[] auto_num_spikes;
  delete[] auto_dirty_ratio;
  delete[] clu_that_will_be_deleted;
}
