#ifndef libelectro_h_included // so that this is include only once
#define libelectro_h_included
#include <string>
#include "read_data_file.h" // include the read_data_file class
#define MAXLINE 1000
#define MAXFILENAMELENGTH 255 // for data_file_si
#define MAXNUMBERFILES 100 // for group_data_file_si
using namespace std;

/********************************************************
Declarations of the functions in libelectro library

The definition of each function is in each corresponding
source files.

Depreciated: the function might be removed in a near future

Need modifications: the function might be changed slightly. 
                    This is optimization.
********************************************************/
/********************************************************
functions defined in math_functions.cpp
********************************************************/
// descriptive linear statisitics
double mean(int num_data, double* data); // depreciated
double mean(int num_data, double* data, double invalid);
float mean(int num_data, float* data, float invalid);
double mean(int num_data, short int* data); // depreciated
double mean(int num_data, short int* data, short int invalid); 
int compare_doubles (const void *a, const void *b);
double median(int num_data, double* data, double invalid);
double sum (int num_data, double* data); 
double sum (int num_data, double* data, double invalid);
double sum_of_absolute(string prog_name,double* data,int size,double invalid);
double sum_of_product_vectors(string prog_name,double* vector_1,double* vector_2,int size);
double sum_of_product_vectors(string prog_name,short int* vector_1,double* vector_2,int size);
double sum_angular_mvt(string prog_name, double* hd, int size, double invalid);
bool check_data_chronology(string prog_name, int* data, int num_lines);
double standard_deviation(int num_data, double* data, double invalid);
double standard_deviation(int num_data, double* data); // depreciated
double standard_error(int num_data, double* data, double invalid);
double standard_error(int num_data, double* data); // depreciated
int find_num_unique(int num_data, string* data);
int find_num_unique(int num_data, double* data);
int find_num_unique(int num_data, int* data);
bool find_unique(int num_data, string* data, string* list_unique);
bool find_unique(int num_data, int* data, int* list_unique);
bool find_unique(int num_data, double* data, double* list_unique);
short int find_max(int num_data,short int* data);
double find_max(int num_data,double* data);
double find_max(int num_data,double* data, int& index);
int find_max(int num_data, int* data);
int find_max_index(int num_data,double* data);
int find_max_index(int num_data,int* data);
short find_min(int num_data,short* data);
double find_min(int num_data,double* data);
double find_min(int num_data,double* data,double invalid);
int find_min(int num_data,int* data);
int find_min_index(int num_data, double* data);
double z_score(int num_data,double value, double* data, double invalid);
int num_valid(string prog_name, double* array, int size); // depreciated
int num_valid(string prog_name, double* array, int size,double invalid); 
int num_valid_spikes_for_cell(string prog_name, double* array, int* clu, int size,int target_cell,double invalid);
void normalize_from_0_to_1(string prog_name,double* array,int size);
void normalize_max_to_1(string prog_name,double* array,int size); // depreciated
void normalize_max_to_1(string prog_name,double* array,int size,double invalid); 
void normalize_min_to_0(string prog_name,double* array,int size,double invalid); 
void normalized_mean_0(int num_data, double* data);
double linear_mean_clu(string prog_name, int clu_id, int* clu, double* data, int size, double invalid);
void score_to_probability(string prog_name, double* array, double* result, int size);
void score_to_probability(string prog_name, double* array, int size);
void density_distribution(string prog_name, double* data, int data_size, double* dist, int dist_size, double min, double max);
double correlation (string prog_name, short int* x, short int* y, int size, short int invalid);
double correlation (string prog_name, double* x, double* y, int size, double invalid);
double correlation (string prog_name, short int* x, double* y, int size);
void regression_line(string prog_name, double* x, double* y, int size,double invalid,double& a, double& b);
double partial_correlation (string prog_name, double* x, double* y, double* z, int size,double invalid);
double rectification(double x);
// descriptive circular statistics
bool degree_to_radian(string prog_name, double* degree, double* radian, int size);
bool degree_to_radian(string prog_name, double* array, int size);
double degree_to_radian(double degree);
bool radian_to_degree(string prog_name, double* radian, double* degree, int size);
bool radian_to_degree(string prog_name, double* array, int size);
double radian_to_degree(double radian);
double mean_direction(string prog_name,double * array, int size);
double mean_vector_length(string prog_name,double * array, int size);
double mean_vector_length_weighted(string prog_name,double * array,double * w, int size);
double circular_variance(string prog_name, double * array, int size);
double circular_standard_deviation(string prog_name,double * array, int size);
double linear_circular_correlation (string prog_name, double* x, double *c, int size, double invalid);
// to form possible pairs from two lists of id
int num_possible_pairs(int num_cells);
int num_possible_pairs(int size1, int size2, int* clu1, int* clu2);
void make_pairs(int num_cells, int* clu1, int* clu2);
void make_pairs(int num_cells, int* cells, int* clu1, int* clu2);
void make_pairs(int size1, int size2, int* clu1, int* clu2, int* p1,int* p2);
int num_cells_in_pairs(int size,int* clu1, int*clu2);
void cell_list_from_pairs(int size,int* clu1, int*clu2,int*cells);

// arrays manipulations
void set_array_to_value (int* array, int array_size, int value);
void set_array_to_value (double* array, int array_size, double value);
int set_random_true (bool* array, int array_size,int number_to_be_set_true);
void shuffle_vector(double* data,int size);
void shuffle_vector(double* data,int size,double* shuffled_data);
void shift_vector_circular_boundry_conditions(double* data, int size, double* shifted_data);
// statistical analysis circular data
double rayleigh_test(string prog_name, double * array,int size);
bool circ_stats_spikes(string prog_name,double* deg_spike,int* clu, int num_spikes, 
		       int* circ_n, double* mean_direction,  double* mean_vector_length,
		       double* circ_standard_deviation, double* rayleigh_p, int num_cells);
bool circ_stats_firing_rate_histogram(string prog_name,double* histo,int num_bins,int valid_spikes, double& mean_direction,  double& mean_vector_length, double& rayleigh_p);

double rayleighp(double z,double n); // depreciated
double zscore1tail(double x); // depreciated
void hux_circircor(double *X,double *Y,int N, int linearx, double *result); // depreciated
bool linear_circular_correlation_spikes(string prog_name, double* lin, double* circ,
					int* clu, int num_spikes, int* cells,
					int num_cells, double invalid, double* results); // need modifications
bool linear_circular_correlation_one_cell(string prog_name, double* lin, double* circ, // need modifications
					  int* clu, int num_spikes, int target_cell,
					  double invalid, double* results);


// mics math functions
double distance(double x1, double y1, double x2, double y2);
double direction(double x1, double y1, double x2, double y2);
int factorial(int number);
unsigned long factorial( unsigned long number );
double poisson_probability(string prog_name, int occurence_k, double expected_occurence); // need testing
void poisson_probability (string prog_name, int* occurence_k, double* expected_occurence, // need testing
			  double* prob, int n);
int num_modes_circular_histogram(string prog_name,double* histo,int num_bins_total,int num_repetitions);
void make_morlet_wavelet(double frequency, double wavelet_standard_deviation_t, 
			 int size,int sampling_rate,double* wavelet, double position_in_ms);
bool make_moralet_wavelet_family(string prog_name, int min_freq, int max_freq,
				 double num_freq_per_Hz, int size_of_wavelet, int sampling_rate,
				 double wavelet_standard_deviation, double* wavelet_family,
				 int size, bool for_fft);
void autocorrelation_array(string prog_name,int size_array,double* data,int size_auto, double* autocorr,
			   int min_for_corr); // need modifications
void gaussian_kernel(string prog_name, double* kernel,int size, double standard_deviation);
void gaussian_kernel(string prog_name, double* kernel,int x_size,int y_size, double standard_deviation);
int random_gaussian(string prog_name, double mean, double standard_deviation,double* data, int num_data);
double complementary_error_function(double x);
double z_score_to_probability(double z);
double probability_to_z_score(double probability);
double fisher_transformation_r_to_z(double r);
double fisher_transformation_z_to_r(double z);
double rank_sum(double* rank,int* group,int n_1, int n_2);
void rank_array(double* data, double* rank, int n);
void confidence_intervals(double* dist, int n, double interval_probability, double increment, double& low_interval, double& high_interval);
double probability_of_being_equal_or_larger(double* dist, int n,double critical_value);
double probability_of_being_equal_or_smaller(double* dist,int n, double critical_value);
int wilcoxon_matched_pairs_signed_rank_test(string prog_name,double* data_1,int n_1,double* data_2,int n_2,double invalid,double& res_w, double& res_w_prime,int& res_n_1, int& res_n_2, double& res_p_one_tailed, double& res_p_two_tailed);
void wilcoxon_rank_sum_test(string prog_name, double* data_1, int n_1, double* data_2, int n_2,double invalid, double& res_w,double& res_w_prime, int& res_n_1,int& res_n_2, double& res_p_one_tailed, double& res_p_two_tailed);
int comparison_function_double(const void *x, const void *y); 
double heading_delta(double h1, double h2);
void linearize_circular_data(double* hd,double* hd_lin, int size, double invalid);
void linear_interpolation_minus_one(double *data, int size);
double ss_distance_points_ellipse(double* x, double* y, int num_points, double a, double b, double rotation);
void rotate_point(double x, double y, double rotation_radian, double& res_x, double& res_y);
double distance_to_ellipse(double x,double y,double a,double b);


struct spike // data to store res clu together for sorting
{
  int res; // res value of the spike
  int clu; // cluster of the spike
  bool selected; // flag for selection
  int rand; // store a random number for sorting
};
// function to sort spikes based on random numbers with qsort
static int cmp_spike_rand(const void *p1, const void *p2)
{
  int y1 = ((const struct spike*)p1)->rand;
  int y2 = ((const struct spike*)p2)->rand;
  if (y1 < y2)
    return -1;
  if (y1 > y2)
    return 1;
  return 0;
}
// function to sort spikes based on res values with qsort
static int cmp_spike_res(const void *p1, const void *p2)
{
  int y1 = ((const struct spike*)p1)->res;
  int y2 = ((const struct spike*)p2)->res;
  if (y1 < y2)
    return -1;
  if (y1 > y2)
    return 1;
  return 0;
}




/****************************************************************
Functions defined in smooth_functions.cpp
*****************************************************************/
void smooth_double_gaussian(string prog_name,double* array, int array_size, double smooth, double invalid);
void smooth_double_gaussian_degrees(string prog_name,double* array, int array_size,double smooth, double invalid);
void smooth_double_gaussian_circular(string prog_name,double* array, int array_size, double smooth, double invalid);
void smooth_double_gaussian(string prog_name,double* array, int x_size, int y_size, double smooth, double invalid);
void smooth_gauss_x_only(double *data, int num_bins_x, int num_bins_y, int smoothing_factor,double invalid);


/****************************************************************
Structures to read data file                                     
****************************************************************/
struct data_file_si // data_file_short_integer
{
  char *file_name;
  int file_descriptor;
  int num_channels; 
  off_t file_size; 	                // length of the file in bytes
  long num_samples_in_file; 	// file_length/byte_per_sample
  short int* data_block;      // pointer to store the data from file
  int num_samples_in_complete_block; // number of samples in the complete blocks
  int block_size; // in bytes
};


/***************************************************************
Functions define in data_file_si.cpp         
**************************************************************/
int init_data_file_si(struct data_file_si* df,const char *file_name,int num_channels);
int clean_data_file_si(struct data_file_si* df);
int data_file_si_load_block(struct data_file_si* df, long int start_index, long int size);
int data_file_si_get_data_one_channel(struct data_file_si* df, int channel_no, short int* one_channel, long int start_index, long int end_index);
int data_file_si_get_data_all_channels(struct data_file_si* df, short int* data, long int start_index, long int end_index);
int data_file_si_cut_data_file(struct data_file_si* df, char* new_name,long int start_index, long int end_index);


/**********************************************************
 Structure to read from a group of dat files like if there was
only one big dat file
**********************************************************/
struct group_data_file_si
{
  int num_files;
  int num_channels;
  struct data_file_si *file_group; // to hold the group of file
  long* resofs; // start sample of each file
  long num_samples_all_files;
  int last_file_index;
};
int init_group_data_file_si(struct group_data_file_si* gdf, string* file_names,int num_files,int num_channels);
int group_data_file_si_get_data_one_channel(struct group_data_file_si* gf,int channel_no, short int* one_channel, long int start_index, long int end_index);
int clean_group_data_file_si(struct group_data_file_si* gdf);



/*****************************************************************
Functions defined in text_file_functions.cpp
******************************************************************/
int num_columns(string line);
int num_columns(ifstream &file);
bool file_length(string prog_name, string file_name, int& num_lines);
bool file_num_columns(string prog_name, string file_name, int& num_col);
bool read_fisrt_value(string prog_name, string file_name, int& value);
bool read_one_column_file(string prog_name, string file_name,int* data, int num_lines);
bool read_one_column_file(string prog_name, string file_name,string* data, int num_lines);
bool read_one_column_file(string prog_name, string file_name,double* data, int num_lines);
bool read_two_columns_file(string prog_name, string file_name,int* data1,int* data2, int num_lines);
bool read_two_columns_file(string prog_name, string file_name,double* data1,double* data2, int num_lines);
bool read_two_columns_file(string prog_name, string file_name,int* data1,double* data2, int num_lines);
bool read_three_columns_file(string prog_name, string file_name,int* data1,int* data2, int* data3, int num_lines);
bool read_three_columns_file(string prog_name, string file_name,string* data1,int* data2, double* data3, int num_lines);
bool read_three_columns_file(string prog_name, string file_name,string* data1,int* data2, int* data3, int num_lines);
bool read_three_columns_file(string prog_name, string file_name,int* data1,int* data2, double* data3, int num_lines);
bool read_three_columns_file(string prog_name, string file_name,string* data1,double* data2, double* data3, int num_lines);
bool read_three_columns_file(string prog_name, string file_name,double* data1,double* data2, double* data3, int num_lines);
bool read_three_columns_file(string prog_name, string file_name, int* data1,double* data2, double* data3, int num_lines);
bool read_four_columns_file(string prog_name, string file_name,string* data1,int* data2, int* data3, double* data4, int num_lines);
bool read_four_columns_file(string prog_name, string file_name,int* data1,double* data2, double* data3, double* data4, int num_lines);
bool read_four_columns_file(string prog_name, string file_name,string* data1,string* data2, int* data3, double* data4, int num_lines);
bool read_four_columns_file(string prog_name, string file_name,string* data1,double* data2, double* data3, double* data4, int num_lines);
bool read_four_columns_file(string prog_name, string file_name,string* data1,string* data2, double* data3, double* data4, int num_lines);
bool read_four_columns_file(string prog_name, string file_name, int* data1, string* data2, int* data3, int* data4, int num_lines);
bool read_four_columns_file(string prog_name, string file_name, char* data1, double* data2, int* data3, int* data4, int num_lines);
bool read_five_columns_file(string prog_name, string file_name,int* data1,int* data2, int* data3, int* data4, int* data5, int num_lines);
bool read_five_columns_file(string prog_name, string file_name, int* data1, char* data2, double* data3, int* data4, int* data5, int num_lines);
bool read_clu_file(string prog_name, string file_name,int* data, int num_lines, int& num_cells);
bool read_fet_file(string prog_name, string file_name,int** data, int num_lines);
bool read_file_x_columns(string prog_name, string file_name,int num_columns,double **data,int num_lines);
bool write_one_column_file(string prog_name, string file_name, int* data, int num_lines);
bool write_clu_file(string prog_name, string file_name, int cell_num, int* data, int num_lines);
bool write_fet_file(string prog_name, string file_name, int fet_columns,int** data, int num_lines);

/*****************************************************************
Functions to work with intervals
******************************************************************/
bool check_interval_chronology(string prog_name, int num_lines, int* start, int* end);
bool check_interval_chronology_between(string prog_name,int num_lines,int* start,int* end);
bool check_interval_chronology(string prog_name,int data_lines, int* data_1,int* data_2,int* data_3,int* data_4, int*data_5);
bool check_interval_chronology_within(string prog_name,int num_lines,int* start,int* end);
bool check_interval_chronology_start(string prog_name, int num_lines, int* start, int* end);
int get_longest_interval_length(string prog_name, int num_lines, int* start, int* end);
bool make_sure_interval_ends_before_end_file(string prog_name, int num_lines, int* start, int* end, int file_length);
bool join_overlapping_and_adjacent_intervals(string prog_name, int* start,int* end, int& num_lines);
bool join_adjacent_intervals(string prog_name,int* start,int* end,int& num);
int num_intervals_after_reverse(string prog_name,int* start,int* end,int num_intervals,int start_of_first_interval,int end_of_last_interval);
int intervals_after_reverse(string prog_name,int* start, int* end, int num_intervals,int start_of_first_interval,int end_of_last_interval,int* new_start, int* new_end);
int num_intervals_after_joining_AND(string prog_name, int* start_1,int* end_1,int num_1,int* start_2,int* end_2,int num_2);
bool join_two_lists_of_intervals_AND(string prog_name,int* start_1,int* end_1,int num_1,int* start_2,int* end_2,int num_2,int* start_res,int* end_res);
bool get_phase(string prog_name,int* res,int res_lines,int* beg_cycle,int* end_cycle,int cycle_lines,int* start_interval_index, int* end_interval_index, int interval_lines, double* phase);
bool make_phase_histograms_all_cells(string prog_name, double* deg_spikes,int* clu,int res_lines, double* histo,int histo_lines,int num_cells,int bins_per_histo,int deg_per_cycle,int num_repetitions);
bool make_phase_histograms_all_cells(string prog_name,int* res, int* clu,int res_lines, int* beg_cycle, int* end_cycle, int cycle_lines, double* histo, int histo_lines, int num_cells, int bins_per_histo, int deg_per_cycle, int num_repetitions);
bool make_phase_histograms_all_cells(string prog_name, int* res,int* clu,int res_lines,int* cycle_1,int* cycle_2,int* cycle_3,int* cycle_4,int* cycle_5, int cycle_lines, double* histo,int histo_lines, int num_cells, int bins_per_histo,int deg_per_cycle,int num_repetitions);
int res_value_from_degree(double degree, int cycle_1, int cycle_2);
int res_value_from_degree(double degree, int cycle_1, int cycle_2, int cycle_3, int cycle_4, int cycle_5);
bool make_phase_histograms_all_cells_probability(string prog_name, int* res, int* clu, int res_lines, int* beg_cycle, int* end_cycle, int cycle_lines, double* histo, int histo_lines, int num_cells, int bins_per_histo, int deg_per_cycle, int num_repetitions, int* start_interval, int* end_interval, int interval_lines); 
bool make_phase_histograms_all_cells_probability(string prog_name, int* res, int* clu, int res_lines, int* cycle_1, int* cycle_2, int* cycle_3, int* cycle_4, int* cycle_5, int cycle_lines, double* histo, int histo_lines, int num_cells, int bins_per_histo, int deg_per_cycle, int num_repetitions, int* start_interval, int* end_interval, int interval_lines);
bool res_index_for_one_interval(string prog_name, int start, int end, int res_lines,int* res, int& start_interval_index, int& end_interval_index);
bool res_index_for_intervals(string prog_name, int& interval_lines, int* start, int* end, int res_lines, int* res, int* start_interval_index,int* end_interval_index);
bool window_inside_interval(int interval_lines,int* start_interval, int* end_interval,int start_window,  int end_window);
bool set_res_outside_interval_to_minus_one(int interval_lines, int* start_interval_index,int* end_interval_index,int res_lines,int* res);
bool set_res_not_inside_interval_to_minus_one(int interval_lines, int* start_interval_index,int* end_interval_index,int res_lines,int* res);
void are_spikes_within_intervals(int* res, int res_lines,int* start_interval_index,int* end_interval_index,int interval_lines,bool* spike_is_inside);
bool get_mean_phase_in_position_bands(string prog_name,int target_cell,int* clu,double* phase, double* x_spike,int array_size, int num_field_divisions, double* results, double num_pixels_per_division);
bool get_vector_length_in_position_bands(string prog_name,int target_cell,int* clu,double* phase, double* x_spike,int array_size, int num_field_divisions, double* results, double num_pixels_per_division);

bool spike_phase(string prog_name, int* beg_cycle, int* end_cycle, int cycle_lines, int* res, int res_lines, double* phase_spike);
bool spike_phase(string prog_name, int* cycle_1, int* cycle_2, int* cycle_3, int* cycle_4, int* cycle_5, int cycle_lines, int* res,  int res_lines,double* phase_spike);
bool spike_phase(string prog_name, int* beg_cycle, int* end_cycle, int cycle_lines,  int* res, int res_lines, double* phase_spike, int* start_interval, int* end_interval, int interval_lines);
double get_firing_rate(string prog_name, int target_clu, int* res, int* clu, int res_lines, int start_time, int end_time, int res_sampling_rate);
bool bootstrap_multimodal_circular(string prog_name, double* deg_spike,int* clu, int res_lines,int num_cells,int num_modes_null_hypothesis, int num_bootstrapping_cycles, double* results_p, double* results_z, int* cells,int cell_lines);
int shift_spike_train(int* res, int* clu,int res_lines, int res_sampling_rate, int min_shift_ms);
int keed_spikes_withing_burst(int* res, int* clu, int res_lines, int res_sampling_rate, double burst_threshold_ms); 
int keed_random_spikes_as_burst(int* res, int* clu, int res_lines, int num_cells, int res_sampling_rate, double burst_threshold_ms);
int jitter_spikes(int* res, int* clu, int res_lines, int res_sampling_rate, double max_jitter_ms);


/*****************************************************************
Functions from correlation_functions.cpp 
******************************************************************/
void print_auto(int clu_no,int*histo,int histo_size,double res_per_bin);
void print_auto(int clu_no,double*histo,int histo_size,double res_per_bin);
void normalization_histogram(int *histo,double *normalized_histo,int histo_size);
void normalization_histogram(double *histo,double *normalized_histo,int histo_size);
void normalization_histogram(double *histo,int histo_size);
double cofiring(string prog_name,int clu1,int clu2,int* res,int* clu, int res_lines,int window_size,int *start_interval_index,int* end_interval_index,int interval_lines);
void print_cofiring_events(string prog_name,int clu1,int clu2,int* res,int* clu, int res_lines,int window_size,int* start_interval,int* end_interval,int *start_interval_index,int* end_interval_index,int interval_lines,int sampling_rate);
double anti_cofiring(string prog_name,int clu1,int clu2,int* res,int* clu,int res_lines, int window_size,int *start_interval_index, int* end_interval_index, int interval_lines);
double cofiring_probability(string prog_name,int clu1,int clu2,int* res,int* clu,int res_lines,int window_size,int *start_interval_index,int* end_interval_index,int interval_lines);
double cofiring_probability_both_cells(string prog_name, int clu1,int clu2, int* res, int* clu, int res_lines, int window_size, int *start_interval_index, int* end_interval_index, int interval_lines);
bool instantaneous_firing_rate(string prog_name, int* res, int* clu, int res_lines, int window_size, double* firing_rate, int* start_interval_index,int* end_interval_index, int interval_lines, int sampling_rate_res);
bool  number_spikes_per_cell_in_windows(string prog_name,int* res, int* clu, int res_lines, int window_size_res, int * cell_list, int number_cells, double* firing_rate_in_windows, int firing_rate_in_windows_lines, int* start_interval_index, int* end_interval_index, int interval_lines, int & number_valid_windows);
bool  number_spikes_per_cell_in_windows(string prog_name,int* res, int* clu, int res_lines, int window_size_res, int * cell_list, int number_cells, double* firing_rate_in_windows, int firing_rate_in_windows_lines, int* start_interval_index, int* end_interval_index, int interval_lines, int & number_valid_windows,int* window_res_time);
bool  number_spikes_per_cell_in_windows(string prog_name,int* res, int* clu, int res_lines, int window_size_res, int * cell_list, int number_cells, double* firing_rate_in_windows, int firing_rate_in_windows_lines);
bool  firing_rate_per_cells_time_windows(string prog_name, int* res, int* clu, int res_lines, int bin_size_res, double kernel_sd_res, int * cell_list, int number_cells,  double* firing_rate_in_bins, double* res_time_per_bin, int firing_rate_in_bins_lines, int& num_valid_bins, int* start_interval, int* end_interval, int* start_interval_index, int* end_interval_index, int interval_lines, int res_sampling_rate);
int number_valid_windows(string prog_name,int* res, int res_lines,int* start_interval_index,int* end_interval_index,int interval_lines, int window_size_res);
void autocorrelation(int clu_no, int* clu, int* res, int res_lines,int* histo,int histo_size, int window_size);
int autocorrelation(int clu_no, int* clu, int* res, int res_lines, double* histo, int histo_size, int window_size, int* start_interval_index, int* end_interval_index, int interval_lines);
int autocorrelation(int clu_no, int* clu, int* res, int res_lines, double* histo, int histo_size, int window_size, int* start_interval_index, int* end_interval_index, int interval_lines,bool only_first_spike);
int repetitive_firing_interspike_intervals(int clu_no, int* clu, int* res, int res_lines, double* fisi, double* sisi, int* count, int max_num_spikes, int no_spike_window_res, int detection_window_res, int* start_interval_index, int* end_interval_index, int interval_lines,int sampling_rate);
int adaptative_interspike_interval_distance_to_spike(int clu_no, int* clu, int* res, int res_lines, double* fisi, double* sisi, int* count, int number_detection_spikes, int number_distance_bins, double* distance_min_res, double* distance_max_res, int detection_window_res,  int * start_interval_index, int * end_interval_index, int interval_lines, int sampling_rate);
void identify_burst_spikes(int* clu,int* res, int* burst,int res_lines,int max_burst_res);
void identify_spike_bursts(int* cells, int cell_lines, int* clu,int* res, int res_lines,int max_burst_res,int* burst_res, int* burst_clu, int & burst_lines);
void identify_isolated_spikes(int* clu,int* res, int* burst,int res_lines,int min_isolated_spike_res);

void probability_autocorrelation(int clu_no, int* clu, int* res, int res_lines, double* histo, int histo_size, int window_size, int* start_interval_index, int* end_interval_index, int interval_lines);
void probability_autocorrelation(int clu_no, int* clu, int* res, int res_lines, double* histo, int histo_size, int window_size, int* start_interval_index, int* end_interval_index, int interval_lines,bool only_first_spike);
void cumulative_autocorrelation(double* one_histo, int size);
int probability_spikes_per_event(string prog_name, int* cells, int cell_lines, int* clu, int* res, int res_lines, int* start_event_index, int*  end_event_index, int events_lines, double* histo,  int max_spikes_per_event,  int* start_interval_index, int* end_interval_index, int interval_lines);
int cross_correlation_events(string prog_name,int* cells,int cell_lines, int* clu, int* res, int res_lines, int* events, int events_lines, double* histo, int histo_size,int window_size, int* start_interval_index, int* end_interval_index, int interval_lines);
int cross_correlation_events_first_spike(string prog_name,int* cells,int cell_lines, int* clu, int* res, int res_lines, int* events, int events_lines, double* histo, int histo_size,int window_size, int* start_interval_index, int* end_interval_index, int interval_lines);
int cross_correlation_events_firing_rate(string prog_name, int* cells, int cell_lines,int* clu, int* res,int res_lines, int* events, int events_lines, double* histo, int histo_size, int window_size, int sampling_rate, int* start_interval_index, int* end_interval_index,int* start_interval, int* end_interval, int interval_lines);
double get_dirty_ratio_autocorrelation(int num_bins_histo, int *data, double ms_per_bin);
void crosscorrelation(int clu_no1, int clu_no2, int* clu, int* res, int res_lines, double* histo,int histo_size, int window_size);
void crosscorrelation(int clu_no1, int clu_no2, int* clu, int* res, int res_lines, int* histo,int histo_size, int window_size);
void crosscorrelation(int clu_no1, int clu_no2, int* clu, int* res, int res_lines, double* histo, int histo_size, int window_size, int* start_interval_index, int* end_interval_index, int interval_lines);

void probability_crosscorrelation(int clu_no1, int clu_no2, int* clu, int* res, int res_lines, double* histo, int histo_size, int window_size, int* start_interval_index, int* end_interval_index, int interval_lines);
void probability_crosscorrelation_rank(int clu_no1, int clu_no2, int* clu, int* res, int res_lines, int rank, int* rank_array, double* histo, int histo_size, int window_size, int* start_interval_index, int* end_interval_index, int interval_lines);
void spike_rank_in_burst(int* clu, int* res, int res_lines, int* rank, int burst_length_res_value);
int get_num_spikes_in_histo(int num_bins, int* data); // depreciated (should use sum())
int jitter_first_spike_per_cell(string prog_name, int* cells,int cell_lines,int* clu, int* res,int res_lines,int* events,int events_lines,int event_duration_res,int* start_interval,int* end_interval, int interval_lines, double* jitter_first_spike, int* number_first_spikes,double* latency_first_spike,double* proportion_events_with_spike);
int jitter_first_spike_per_cell_random(string prog_name, int* cells,int cell_lines,int* clu, int* res,int res_lines,int* events,int events_lines,int event_duration_res,int* start_interval,int* end_interval, int interval_lines, double* jitter_first_spike, int* number_first_spikes,double* latency_first_spike,double* proportion_events_with_spike);

/****************************************************************
functions from postscript_functions.cpp
****************************************************************/
void get_score_into_graph(string graph_name, double x_bin, double y_bin, double* graph_score, string* name, double* x, double* y, double* score, int num_lines);
void get_score_into_graph(string graph_name, double* bin_list,int num_bins_in_list, double* graph_score, string* name, double* x, double* score, int num_lines);
void set_colours_blue_green_red(int num_data,double* data,double* blue,double* green,double* red);
void set_colours_dark_blue_red(int num_data,double* data,double* blue,double* green, double* red);
void set_colours_blue_green_red_autocorrelation(int num_data,double* data,double* blue,double* green,double* red);
void set_colours_blue_red(int num_data, double* data, double* blue, double* green, double* red);
void set_colours_grey_scale(int num_data,double* data, double* blue,double* green, double* red);
void print_postscript_2d_maps(int num_maps,double max_x,double max_y,double* red,double* green,double* blue,string* map_names,string title);
void print_postscript_histo_band(int num_graphs,double* max_per_graph, double* min_per_graph,double* bin_list, int num_bins_per_graph, double* score, string* map_names, string title, bool with_tics_x_axis,int number_x_tics);
void print_colour_tetrode(int chan_no);
void print_postscript_eeg(int num_channels, int num_samples, short int* data, double start_time, double end_time, string title);

/*****************************************************************
Functions defined in spatial_functions
******************************************************************/
bool is_map_empty(int size, double* map);
void map_size(double *x_whl, double *y_whl, int whl_lines, double pixels_per_bin_x, double pixels_per_bin_y, bool with_x_opt, bool with_y_opt,int x_bins_opt, int y_bins_opt, int& num_bins_x, int& num_bins_y, int& total_bins);
void map_size_power_2(double *x_whl,double *y_whl,int whl_lines,double pixels_per_bin_x,double pixels_per_bin_y,int& num_bins_x,int& num_bins_y,int& total_bins);
void map_size_autocorrelation(double *x_whl,double *y_whl,int whl_lines,double pixels_per_bin_x,double pixels_per_bin_y,int& num_bins_x,int& num_bins_y,int& total_bins);
void map_size(double *x_whl, int whl_lines, double pixels_per_bin_x, bool with_x_opt, int x_bins_opt, int& num_bins_x, int& total_bins);
int get_num_spikes_one_cell(string prog_name, int target_cell, int start_index, int end_index, int* res, int* clu, int  res_lines);
int get_num_spikes_one_cell_phase_band(string prog_name, int target_cell, int start_index,int end_index, int* res, int* clu, int  res_lines, double min_phase, double max_phase, double* phase_spike);
void get_x_and_y_bin_from_index(int x_bins,int y_bins,int index, int& x_bin,int& y_bin);
int get_index_from_x_and_y_bin(int x_bins, int y_bins, int x_bin,int y_bin);
void get_x_and_y_position_from_index(int x_bins,int y_bins,double x_pixels_per_bin, double y_pixels_per_bin, int index, double& x_position, double& y_position);
void get_x_and_y_position_from_res(string prog_name, int num_bins_x, int num_bins_y, int res, double *x_whl, double *y_whl, int whl_lines, int res_samples_per_whl_sample, double& x_position, double& y_position);
void occupancy_map(int x_bins,int y_bins, double pixels_per_bin_x,double pixels_per_bin_y, double *x_whl,double *y_whl,int whl_lines, double *map, double ms_per_sample,int *start_interval, int *end_interval, int interval_lines, int res_samples_per_whl_sample);
void spike_triggered_occupancy_map(int x_bins,int y_bins, double pixels_per_bin_x,double pixels_per_bin_y, double *x_whl,double *y_whl,int whl_lines, double *map, double ms_per_sample,int *start_interval, int *end_interval, int interval_lines, int res_samples_per_whl_sample,int* res, int* clu, int res_lines, int target_cell,double min_isi_ms, double max_isi_ms,int res_sampling_rate, double* x_spike,double* y_spike);

void spike_triggered_occupancy_hd_histo(int num_bins, double degrees_per_bin, double *hd_whl,int whl_lines, double *histo, double ms_per_sample,int *start_interval, int *end_interval, int interval_lines, int res_samples_per_whl_sample,int* res, int* clu, int res_lines, int target_cell,double min_isi_ms,double max_isi_ms,int res_sampling_rate, double* hd_spike);

void print_spike_triggered_path_per_cell(string prog_name,int* cells,int num_cells,double* x_whl,double* y_whl, int whl_lines,int* res, int* clu, int res_lines, double* x_spike, double* y_spike, int* start_interval, int* end_interval, int interval_lines, double ms_per_sample, int res_samples_per_whl_sample, int time_ms_around_spike,int res_sampling_rate);
void print_spike_triggered_spikes_per_cell(string prog_name,int* cells,int num_cells,double* x_whl,double* y_whl, int whl_lines,int* res, int* clu, int res_lines, double* x_spike, double* y_spike, int* start_interval, int* end_interval, int interval_lines, double ms_per_sample, int res_samples_per_whl_sample, int time_ms_around_spike,int res_sampling_rate);
void mean_speed_map(string prog_name, int num_bins_x,int num_bins_y, double pixels_per_bin_x, double pixels_per_bin_y, int  total_bins, double* x_whl, double* y_whl, int whl_lines, int* start_interval, int* end_interval, int interval_lines, double* speed_map, double ms_per_sample, int res_samples_per_whl_sample, int res_sampling_rate, double smoothing_factor, double pixels_per_cm);
void update_occupancy_map(int x_bins, int y_bins, double pixels_per_bin_x, double pixels_per_bin_y, double *x_whl,  double *y_whl, int whl_lines, double *map, double ms_per_sample, int start_interval, int end_interval, int res_samples_per_whl_sample);
void occupancy_histogram(int x_bins,double pixels_per_bin_x,double *x_whl, int whl_lines, double *map,  double ms_per_sample,int *start_interval, int *end_interval,int interval_lines, int res_samples_per_whl_sample, int num_repetitions);
bool spike_head_direction(string prog_name, double *x_whl, int whl_lines, int *res, int res_lines, double *x_spike, int res_samples_per_whl_sample);
bool spike_head_direction(string prog_name, double *x_whl, int whl_lines, int *res, int res_lines, double *x_spike, int res_samples_per_whl_sample,int* start_interval, int* end_interval, int interval_lines);
bool spike_position(string prog_name, double *x_whl, double *y_whl, int whl_lines, int *res, int res_lines, double *x_spike, double *y_spike, int res_samples_per_whl_sample);
bool spike_position(string prog_name, double *x_whl, double *y_whl, int whl_lines, int *res, int res_lines, double *x_spike, double *y_spike, int res_samples_per_whl_sample, int* start_interval,int* end_interval, int interval_lines);
bool spike_position(string prog_name, double *x_whl, int whl_lines, int *res,int res_lines,double *x_spike, int res_samples_per_whl_sample);
bool spike_position(string prog_name, double *x_whl, int whl_lines, int *res, int res_lines, double *x_spike, int res_samples_per_whl_sample, int* start_interval, int* end_interval, int interval_lines);
void update_spike_count_map (int x_bins, int y_bins, double pixels_per_bin_x, double pixels_per_bin_y,int* map, double *x_spike, double *y_spike,int *res, int *clu, int res_lines, int target_cell, int start_interval, int end_interval);
void firing_map_from_spike_count_and_occ_maps(int* spike_count_map, double* occ_map, double* fr_map, int num_bins);
void get_limits_linear_field (int num_bins, double* field,int& start_x, int& peak_x,int& end_x, double& max_fr, int percent_of_peak_limit);
void create_place_field(int x_bins,int y_bins, double pixels_per_bin_x, double pixels_per_bin_y, double *x_spike, double *y_spike, int *clu, int res_lines, int target_cell, double *occupancy_map, double *place_field);
void spike_triggered_place_map(int x_bins,int y_bins, double pixels_per_bin_x, double pixels_per_bin_y, double *x_spike, double *y_spike, int* res, int *clu, int res_lines, int target_cell1,int target_cell2, double *occupancy_map, double *place_map, double min_isi_ms, double max_isi_ms,int res_sampling_rate);
void spike_triggered_hd_histo(int num_bins,double degrees_per_bin, double *hd_spike,int& num_valid_spikes, int* res, int *clu, int res_lines, int target_cell1,int target_cell2, double *occupancy_map, double *histo, double min_isi_ms, double max_isi_ms,int res_sampling_rate);
void spike_triggered_hd_histo(int num_bins,double degrees_per_bin, double *hd_spike,int& num_valid_spikes, int* res, int *clu, int res_lines, int target_cell,double *occupancy_map, double *histo, double min_isi_ms, double max_isi_ms ,int res_sampling_rate);
void reference_triggered_hd_histo(int num_bins,double degrees_per_bin, double *hd_spike, int& num_valid_spikes, int* resr, int* clur, double* hd_reference, int reference_lines, int* res, int *clu, int res_lines, int target_cell,double *occupancy_map, double *histo, double min_isi_ms, double max_isi_ms ,int res_sampling_rate);
void create_place_field_phase_band( int x_bins, int y_bins, double pixels_per_bin_x, double pixels_per_bin_y, double *x_spike,  double *y_spike, int *clu, int res_lines, int target_cell, double *occupancy_map,double *place_field, double min_phase, double max_phase, double* phase_spike);
void create_place_field_linear( int x_bins, double pixels_per_bin,double *x_spike, int *clu,int res_lines,int target_cell,	double *occupancy_map,double *place_field,int num_repetitions);
void create_spatio_temporal_map( int x_bins,int y_bins, double pixels_per_bin,int deg_per_bin,double *x_spike, double *deg_spike, int *clu, int res_lines, int target_cell, double *occupancy_map, double *map, int repetitions);
void speed_from_whl(double* x_whl, double* y_whl, double* speed, int whl_lines, int look_back_max, int look_ahead_max, double px_per_cm, int res_sampling_rate, int res_samples_per_whl_sample);
void angular_velocity_from_whd(double* hd, double* angular_velocity, int whl_lines, int look_back_max, int look_ahead_max, int res_sampling_rate, int res_samples_per_whl_sample);
void speed_from_position(double* x, double* y, double* speed, int lines, int look_back_max, int look_ahead_max, double px_per_cm, double sampling_rate);
void speed_from_whl(double* x_whl, double* speed, int whl_lines, int look_back_max, int look_ahead_max, double px_per_cm, int res_sampling_rate, int res_samples_per_whl_sample);
double hux_heading(double delta_x, double delta_y); // depreciated
void create_spatial_autocorrelation_map(string prog_name,double *one_place,double *one_auto, int x_bins_place_map,int y_bins_place_map,int x_bins_auto_map,int y_bins_auto_map,int min_for_correlation);
void spatial_crosscorrelation_map(string prog_name,double *map_1,double *map_2, double *crosscorrelation, int x_bins_place_map,int y_bins_place_map,int x_bins_cross_map,int y_bins_cross_map,int min_for_correlation);
bool map_rotate(string prog_name,double* map,int x_bins,int y_bins,double deg,double invalid);
int get_number_fields_1d(string prog_name, double* one_map_pointer,int map_size, int min_bins_in_field, double threshold_percent, double min_peak_field);
bool get_data_fields_1d(string prog_name, double* one_map_pointer, int map_size, int min_bins_in_field, double threshold_percent, double min_peak_field, double* low_field_limit,double* high_field_limit,double* peak_fr_field,double* field_peak_x,int num_fields,double *x_whl, int whl_lines,double pixels_per_bin_x,int* res,int* clu, int res_lines, int target_cell, int res_samples_per_whl_sample,double ms_per_sample,int* start_interval,int* end_interval, int interval_lines);
bool make_field_firing_map_1d(string prog_name, double low_field_limit, double high_field_limit,double *x_whl, int whl_lines,double* map, int num_bins_field,int* res,int* clu, int res_lines, int target_cell, int res_samples_per_whl_sample,double ms_per_sample,int* start_interval,int* end_interval, int interval_lines);

bool detect_one_field( double* histo, int num_bins, int min_num_bins_fields, double threshold, double set_edges_to_minus_one_until_hz, int& min_x_field, int& max_x_field, int& peak_location, double& peak_field, double invalid);
bool detect_one_field( double* map, int x_bins, int y_bins, int min_num_bins_fields,double threshold, double& mean_x_field,double& mean_y_field, double& max_radius_field,int& num_bins_field,double invalid);
bool detect_one_field( double* map, int x_bins, int y_bins, int min_num_bins_fields, double threshold, double& mean_x_field, double& mean_y_field, double& max_radius_field, int& num_bins_field, double invalid, double* field); // need to be modified because the edge of a field could be treated as a field if the firing rate is above threshold
double detect_and_remove_field(string program_name, double *map,int x_bins,int y_bins,int num_fields_to_detect, int min_num_bins_fields,float threshold, double invalid);
bool grid_closest_peaks_to_middle(string prog_name, double *map, int x_bins, int y_bins, double pixels_per_bin, int num_fields_to_detect, int min_num_bins_fields, float threshold, double invalid, double* x_field_res, double* y_field_res, double* radius_field_res, double* distance_to_mid_res, int* area_field_res, int num_fields_in_res);
double grid_spacing(string prog_name, double *map, int x_bins, int y_bins, double pixels_per_bin, int num_fields_to_detect, int min_num_bins_fields, float threshold, double invalid);
void grid_ellipse(string prog_name, double *map, int x_bins, int y_bins, double pixels_per_bin, int num_fields_to_detect, int min_num_bins_fields, float threshold,double invalid, double& a, double& b, double& ellipse_tilt_direction, double& ellipticity, double& eccentricity);
double grid_orientation(string prog_name,double *map,int x_bins,int y_bins,double pixels_per_bin,int num_fields_to_detect,int min_num_bins_fields,	float threshold,double invalid);
bool grid_correlation_rotation(string prog_name, int target_cell, double* one_auto_map, int auto_num_bins_x, int auto_num_bins_y,double pixels_per_bin,int number_fields_to_detect, int min_num_bins_per_field, double field_threshold, int rotation_degrees, double invalid);
bool print_rotated_maps_for_correlation(string prog_name, int target_cell,double* one_auto_map,int auto_num_bins_x,int auto_num_bins_y,double pixels_per_bin, int number_fields_to_detect, int min_num_bins_per_field, double field_threshold, int rotation_degrees, double invalid);
double gridness_score(string prog_name, double* one_auto_map,int auto_num_bins_x, int auto_num_bins_y, double pixels_per_bin, int number_fields_to_detect, int min_num_bins_per_field, double field_threshold, int rotation_degrees, double invalid);
double gridness_score_all_place_map(string prog_name,double* one_place_map,int num_bins_x,int num_bins_y,double invalid);
bool print_map_for_gridness(string prog_name, int target_cell, double* one_auto_map, int auto_num_bins_x, int auto_num_bins_y, double pixels_per_bin, int number_fields_to_detect, int min_num_bins_per_field, double field_threshold,  double invalid);
double information_score(string prog_name, double* fr_map, double* occ_map, int map_size);
double david_information_score(string prog_name,double* fr_map, double* occ_map, int map_size);

double spatial_coherence(string prog_name, double* fr_map, int num_x_bins, int num_y_bins,double invalid);
double sparsity_score(string prog_name, double* fr_map, double* occ_map, int map_size);
int num_passes_in_field(double* one_field,int num_x_bins,int num_y_bins,double pixels_per_bin_x,double pixels_per_bin_y,double* whl_x,double* whl_y,int whl_lines,int res_sampling_rate,int res_per_whl,int min_pass_duration_ms,int min_pass_exit_time_ms,double invalid);
void pass_in_field_entry_exit_time(double* one_field, int num_x_bins, int num_y_bins, double pixels_per_bin_x, double pixels_per_bin_y, double* whl_x, double* whl_y, int whl_lines, int* entry, int* exit, int res_sampling_rate, int res_per_whl, int min_pass_duration_ms, int min_pass_exit_time_ms, double invalid);
void create_place_firing_maps(string prog_name, int num_bins_x,int num_bins_y,double pixels_per_bin_x, double pixels_per_bin_y, int total_bins, int* cells,int num_cells, double* x_whl, double* y_whl, int whl_lines, int* res,int* clu, int res_lines, double* x_spike, double* y_spike, int* start_interval, int* end_interval, int interval_lines, double* occ_map, double* all_place_fields, double ms_per_sample,int res_samples_per_whl_sample, double smoothing_factor);
void create_place_firing_maps_spike_triggered(string prog_name,int num_bins_x,int num_bins_y, double pixels_per_bin_x,double pixels_per_bin_y,int total_bins,int* cells,int num_cells,double* x_whl,double* y_whl, int whl_lines,int* res, int* clu, int res_lines, double* x_spike, double* y_spike, int* start_interval, int* end_interval, int interval_lines, double* all_occ_maps, double* all_place_maps, double ms_per_sample, int res_samples_per_whl_sample, double smoothing_factor,double min_isi_ms, double max_isi_ms,int res_sampling_rate);

void create_place_cross_firing_maps_spike_triggered(string prog_name,int num_bins_x,int num_bins_y, double pixels_per_bin_x,double pixels_per_bin_y,int total_bins,int* pair1,int* pair2,int num_pairs,double* x_whl,double* y_whl, int whl_lines,int* res, int* clu, int res_lines, double* x_spike, double* y_spike, int* start_interval, int* end_interval, int interval_lines, double* all_occ_maps, double* all_place_maps, double ms_per_sample, int res_samples_per_whl_sample, double smoothing_factor,double min_isi_ms, double max_isi_ms,int res_sampling_rate);
void create_hd_cross_firing_histo_spike_triggered(string prog_name,int num_bins, int degrees_per_bin, int* pair1,int* pair2,int num_pairs,double* hd_whd, int whd_lines,int* res, int* clu, int res_lines, double* hd_spike,int* num_valid_spikes, int* start_interval, int* end_interval, int interval_lines, double* all_occ_histo, double* all_hd_histo, double ms_per_sample, int res_samples_per_whl_sample, double smoothing_factor,double min_isi_ms, double max_isi_ms,int res_sampling_rate);
void create_hd_firing_histo_spike_triggered(string prog_name,int num_bins, int degrees_per_bin, int* cells,int num_cells,double* hd_whd, int whd_lines,int* res, int* clu, int res_lines, double* hd_spike,int* num_valid_spikes, int* start_interval, int* end_interval, int interval_lines, double* all_occ_histo, double* all_hd_histo, double ms_per_sample, int res_samples_per_whl_sample, double smoothing_factor,double isi_min_ms, double isi_max_ms ,int res_sampling_rate);
void create_hd_firing_histo_reference_triggered(string prog_name,int num_bins, int degrees_per_bin, int* cells,int num_cells,double* hd_whd, int whd_lines,int* resr, int* clur, int reference_lines, int* res, int* clu, int res_lines, double* hd_spike,int* num_valid_spikes, int* start_interval, int* end_interval, int interval_lines, double* all_occ_histo, double* all_hd_histo, double ms_per_sample, int res_samples_per_whd_sample, double smoothing_factor,double min_isi_ms, double max_isi_ms ,int res_sampling_rate);

double field_overlap(string prog_name, double* map_one, double* map_two,int map_size,double min_peak, double treshold_field);
double time_field_overlap(string prog_name, double* map_one, double* map_two,double* occ_map, int map_size,double min_peak, double treshold_field);
bool speed_in_windows(string prog_name, int window_size_res, double* speed, int speed_lines, double* instantaneous_speed, int number_windows, int* start_interval, int* end_interval, int interval_lines, int& num_valid_windows);
int num_overlapping_fields(string prog_name, int* clu, double* low_lim, double* peak_loc, double* high_lim, int field_lines);
int overlapping_fields(string prog_name, int* clu, double* low_lim, double* peak_loc, double* high_lim, int field_lines, int* clu1,int* clu2,double* low_lim_1, double* low_lim_2, double* peak_loc_1, double* peak_loc_2,double* high_lim_1, double* high_lim_2);
int peak_distance_cm(string prog_name, double* peak_1, double* peak_2, double px_per_cm,double* distance_cm,int num_pairs);
int crosscorrelation_in_field(int* clu, int* res,  double* x_spike, int res_lines, 
			      double* all_histos, int one_histo_size, int window_size_res, 
			      int* start_interval_index, int* end_interval_index, int interval_lines,
			      int* clu1,int* clu2,double* low_lim_1, double* low_lim_2, double* high_lim_1, double* high_lim_2,int num_pairs);
int identify_border_pixels_in_occupancy_map(double* occ_map, int num_bins_x, int num_bins_y, int* border_map, int* border_x, int* border_y, int& num_bins_border);
int assign_wall_to_border_pixels(string prog_name, int num_bins_x, int num_bins_y, int* border_x, int* border_y, int& num_bins_border,int* wall_id,int* border_map);

int find_border_starting_point(double* occ_map, int num_bins_x, int num_bins_y,int*border_map,int*border_x,int* border_y,int& num_bins_border);
int find_an_adjacent_border_pixel(double* occ_map, int num_bins_x, int num_bins_y,int*border_map,int*border_x,int* border_y,int& num_bins_border);
int shift_map_within_valid_range_x(int num_bins_x, int num_bins_y, double* occ_map,double* one_place_field, int num_x_bins_shift_per_cell);
void shrink_map(double* map, int x_size, int y_size, double* smap, int& sx, int& sy, double invalid);
int detect_head_turns_peak(double* hd, int size, int window_size, int window_slide, double threshold, double* amplitude, int* whl_index,int& num_ht);
int detect_head_turns_trough(double* hd, int size, int window_size, int window_slide, double threshold, double* amplitude, int* whl_index,int& num_ht);
void rotate_around_origine(double x, double y, double& xr, double& yr,double deg);


#endif
/***************************************************************************
functions defined in clustassist_functions.cpp
*****************************************************************************/
void run_klustasist(int num_cells,int num_pairs,int* res,int* clu,int res_lines, int** fet, int fet_columns);
void set_to_false(int num_cells, bool* selected_clusters);
void select_artefact_clusters(int num_cells,int *res, int *clu,int res_lines, int res_sampling_rate, bool *selected_clusters, double dirty_ratio,int min_num_spikes,double ms_per_bin,int auto_window_size_ms);
void set_selected_clusters_to_zero(int num_cells,int *clu,int num_spikes, bool *selected_clusters);
void print_selected_clusters(int num_cells, bool* selected_clusters);
void remove_artefacts(int num_cells, int *res, int *clu, int num_spikes, int res_sampling_rate);
int remove_empty_clusters(int& num_cells,int* clu, int num_spikes);
void change_clu_id(int num_cells,int* old_clu_id,int* new_clu_id, int* clu, int num_spikes);
int get_num_selected(int num_cells, bool* selected_clusters);
void merge_pairs(int* clu1,int* clu2,bool* to_merge,int num_pairs,int* clu,int num_spikes);
void merge_pairs(int* clu1,int* clu2, int num_pairs, int* clu, int num_spikes);
void merge_pair(int clu_old,int clu_new,int* clu,int num_spikes);
void swap_clusters(int clu1, int clu2, int* clu, int num_spikes);
void sort_pairs(int num_pairs,int* clu1,int* clu2,double* data);
void sort_selected_clusters(int num_cells,bool* selected_clusters,int* clu, int num_spikes, double* data);
int sort_clusters_on_auto_dirty_score(int num_cells,int* clu,int* res,int num_spikes,int res_sampling_rate, double ms_per_bin, int window_size_ms, double max_auto_dirty_ratio, int min_spikes_in_auto);
void delete_dirty_clusters_without_clean_cross(int& num_cells,int* clu,int* res,int num_spikes, int res_sampling_rate);
double get_difference_autocorrelation(int num_bins_histo,int* one_auto_histo1,int* one_auto_histo2);
bool join_clusters_cross_auto_scores(int  & num_cells,int* clu,int* res,int num_spikes,int res_sampling_rate, double ms_per_bin,int window_size_ms, double min_spikes_in_cross_only_factor, double max_pair_dirty_ratio_only_factor,double compare_auto_ms_per_bin, double compare_auto_window_size_ms,double max_diff_autocorrelation_differentce_score, int min_spikes_in_auto_main_factor);
bool join_clusters_fet_and_cross_scores(int & num_cells,int* clu,int* res,int num_spikes,int** fet,int fet_columns,int res_sampling_rate,double ms_per_bin,int window_size_ms,double min_error_main_factor,double min_spikes_in_cross_second_factor,double max_pair_dirty_ratio_second_factor);
bool join_clusters_only_fet_score(int & num_cells, int *clu, int num_spikes, int **fet, int fet_columns, double min_error);
void  join_clusters_with_clean_auto(int& num_cells,int *res, int *clu, int num_spikes,int **fet,int fet_columns, int res_sampling_rate);
void join_clusters_with_empty_auto_but_good_crosscorrelation(int& num_cells,int *clu, int *res,int num_spikes,int res_sampling_rate);
void delete_clusters_with_empty_auto_and_noisy(int & num_cells,int *clu,int *res, int num_spikes, int res_sampling_rate);
/*****************************************************************
functions defined in klustasist_functions.cpp
******************************************************************/
void klustasist(int ftno, int clno,int nodt, int* clustpr, int** ftr, int* clu1,int* clu2, double* error,int num_pairs);
double numClusters();
void calcMeans(int clu, int nDims,int nodt, int* clustpr, int** ftr, double* Mean,int& LengthClu);
double calcMeanOfColumnCluster(int ClusNo,int ColumNo);
void fillCovariance(int clu,int nDims, int nodt,int* clustpr, double* Mean, double** Cov,int** ftr, int LengthClu);
void fillDx(int nDims, int nodt, double* Mean,double** Dx, int**ftr);
void fillY(int nDims, int nodt, double** Dx,double** Y, double** InvCov);
double findMax(int *ith ,int *jth, int clno, double** ErrorMat, double** CopyErrorMat);
double calcMeanColP(int Col,int ClustNo,int nodt,int* clustpr, double** JointProb);
void fillJointProb(int nodt,int clno, double** JointProb);
void lubksb(double **a,int n,int *indx,double *b);
double detCov(int nDims, double** Cov, double** LUCov);
void ludcmp(double ** a,int n,double *d);
void ludcmpInv(double **a,int n,int *indx,double *d);
void allocateMems();
void inverse(double **a,double **y,int n);
void seeErrorMatrix();
 
/*****************************************************************
functions defined in filter_functions.cpp
******************************************************************/
bool make_butterworth_filter(int sampling_rate,int filter_length,double* filter_function, double low_pass, double high_pass);
int band_pass_filter_one_channel_fftw(char* prog_name, short* channel_data, int num_samples, int filtered_signal_size, int sampling_rate,double lower_pass, double higher_pass);
int band_pass_filter_one_channel_fftw(char* prog_name, double* channel_data, int num_samples, int filtered_signal_size, int sampling_rate,double lower_pass, double higher_pass);
int dual_band_pass_filter_one_channel_fftw(char* prog_name, short* channel_data, int num_samples, int filtered_signal_size, int sampling_rate, double lower_pass_1, double higher_pass_1, double lower_pass_2, double higher_pass_2);
int power_spectrum_fftw(char* prog_name, double* input_data, int num_samples, int sampling_rate,double* output_frequency, double* output_power);
int power_spectrum_fftw_average_k_segments(char* prog_name, double* input_data, int num_samples, int segment_size, int sampling_rate,double* output_frequency, double* output_power);
int power_spectrum_fftw_2d(char* prog_name, double* input_data, int input_size_x, int input_size_y,int sampling_rate, double* output_power);

int band_pass_filter_one_channel(string prog_name, short* channel_data, int num_samples, int m, int sampling_rate, double lower_pass, double higher_pass); // depreciated for nr3 reasons
int dual_band_pass_filter_one_channel(string prog_name, short* channel_data, int num_samples, int m, int sampling_rate, double lower_pass_1, double higher_pass_1, double lower_pass_2, double higher_pass_2); // depreciated
bool convolution(double* signal, double* response, int size,int sign, double* conv); // depreciated
bool vector_correlation(double* signal, double* response, int size, double* corr); // depreciated
