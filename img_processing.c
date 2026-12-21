#include "img_processing.h"
#include "ppm_io.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static inline int imin(int a, int b) { return a < b ? a : b; }
static inline int imax(int a, int b) { return a > b ? a : b; }

static int clamp(int val, int min, int max) {
    if (val > max) {return max;}
    if (val < min) {return min;}
    return val;
}

/* luma
 * Integer brightness of a pixel, weighted for how the eye sees each channel.
 */
static inline uint8_t luma(Pixel p) {
    return (77 * p.r + 150 * p.g + 29 * p.b) >> 8;
}

/* grayscale
 * Convert the input image to grayscale.
 * Return 0 if successful.
 */
int grayscale(Image *img) {
    const size_t img_data_length = (size_t) img->rows * img->cols;
    uint8_t gray;
    Pixel *data = img->data;
    // assign the gray value for each pixel
    for (size_t i = 0; i < img_data_length; ++i, ++data) {
        gray = luma(*data);
        data->r = data->g = data->b = gray;
    }
    return 0;
}

/* binarize
 * Convert the input image to black and white by thresholding.
 * Return 0 if successful.
 */
int binarize(Image *img, int threshold) {
    // grayscale image first
    grayscale(img);
    const size_t img_data_length = img->rows * img->cols;
    uint8_t gray;
    Pixel *data = img->data;
    // checks each pixel and converts its color to white/black depending on relation to threshold
    for (size_t i = 0; i < img_data_length; ++i, ++data) {
        // could pick any of the three channels
        gray = data->r;
        if (gray < threshold) {
            // set pixel color to black
            data->r = data->g = data->b = 0;
        } else {
            // set pixel color to white
            data->r = data->g = data->b = 255;
        }
    }
    return 0;
}

/* crop
 * Crop the input image given corner pixel locations.
 * Return 0 if successful.
 */
int crop(Image *img,
         int top_left_col, int top_left_row,
         int bottom_right_col, int bottom_right_row) {
    // set cropped image height and width
    size_t new_rows = bottom_right_row - top_left_row;
    size_t new_cols = bottom_right_col - top_left_col;
    Pixel *data = malloc(sizeof(Pixel) * new_rows * new_cols);
    // initialize cropped image data
    if (data == NULL) {
        fprintf(stderr, "Memory allocation failed.\n");
        return 8;
    }
    // iterate through the rows of the new data
    // and copy over the old data in one shot
    for (size_t i = 0; i < new_rows; ++i) {
        memcpy(data + new_cols * i,
               img->data + (top_left_row + i) * img->cols + top_left_col,
               sizeof(Pixel) * new_cols);
    }
    free(img->data);
    // update image with new rows, cols, data
    img->rows = new_rows;
    img->cols = new_cols;
    img->data = data;
    return 0;
}

unsigned char toLowerChar(unsigned char l) {
    if (l < 'a') {
        l ^= 32;
    }
    return l;
}

/* flip
 * Flip the image across the specified axis, 'v' for vertical axis, 'h' for horizontal axis
 * Return 0 if successful
 */
int flip(Image *img, unsigned char axis) {
    // if axis is uppercase, toggle it to lowercase
    axis = toLowerChar(axis);
    Pixel *data = malloc(img->cols * img->rows * sizeof(Pixel));
    if (data == NULL) {
        fprintf(stderr, "Memory allocation failed.\n");
        return 8;
    }
    switch (axis) {
    case 'v':
        for (size_t i = 0; i < (size_t)img->cols; ++i) {
            for (size_t j = 0; j < (size_t)img->rows; ++j) {
                data[j * img->cols + i] = img->data[j * img->cols + (img->cols - (i + 1))];
            }
        }
        break;
    case 'h':
        for (size_t i = 0; i < (size_t)img->rows; ++i) {
            memcpy(data + img->cols * i,
                   img->data + img->cols * (img->rows - (i + 1)),
                   sizeof(Pixel) * img->cols);
        }
        break;
    default:
        free(data);
        return 1;
    }
    free(img->data);
    img->data = data;
    return 0;
}

/* rotate
 * Rotate the image counter-clockwise or clockwise, 'l' for counter-clockwise, 'r' for clockwise
 * Return 0 if successful
 */
int rotate(Image *img, unsigned char direction) {
    direction = toLowerChar(direction);
    Pixel *data = malloc(img->cols * img->rows * sizeof(Pixel));
    if (data == NULL) {
        fprintf(stderr, "Memory allocation failed.\n");
        return 8;
    }
    size_t new_rows = img->cols;
    size_t new_cols = img->rows;
    switch (direction) {
    case 'l':
        // to rotate left, start copying og image data from the top right
        // and move pixel pointer columnwise
        for (size_t i = 0; i < new_rows; ++i) {
            for (size_t j = 0; j < new_cols; ++j) {
                data[i * new_cols + j] = img->data[j * img->cols + (img->cols - (i + 1))];
            }
        }
        break;
    case 'r':
        // to rotate right, start copying og image data from the bottom left
        // and move pixel pointer columnwise
        for (size_t i = 0; i < new_rows; ++i) {
            for (size_t j = 0; j < new_cols; ++j) {
                data[i * new_cols + j] = img->data[(img->rows - (j + 1)) * img->cols + i];
            }
        }
        break;
    default:
        free(data);
        return 1;
    }
    free(img->data);
    img->data = data;
    img->rows = new_rows;
    img->cols = new_cols;
    return 0;
}

/* transpose
 * Transpose the input image.
 * Return 0 if successful.
 */
int transpose(Image *img) {
    // flip image dimensions
    int trans_cols = img->rows;
    int trans_rows = img->cols;
    // allocate space for transpose image data
    Pixel *data = malloc(sizeof(Pixel) * (trans_rows) * trans_cols);
    if (data == NULL) {
        fprintf(stderr, "Memory allocation failed.\n");
        return 8;
    }

    // loop through rows and columns of transpose image data
    for (int i = 0; i < trans_rows; i++) {
        for (int j = 0; j < trans_cols; j++) {
            data[trans_cols * i + j] = img->data[trans_rows * j + i];
        }
    }

    free(img->data);
    // update image with new rows, cols, data
    img->rows = trans_rows;
    img->cols = trans_cols;
    img->data = data;
    return 0;
}

/* computeGrad
 * Helper function to compute the gradient.
 * Return the gradient.
 */
static int computeGrad(Image *img, size_t cols, size_t i) {
    // compute gradient from neighboring pixel values
    // by convolving with sobel 3 x 3 matrix:
    // g_x = [-1  0  1]   g_y = [ 1  2  1]
    //       [-2  0  2]       = [ 0  0  0]
    //       [-1  0  1]       = [-1 -2  1]
    // each directional gradient is scaled by 1/8 to get pixel accurate value
    int grad_x = (-img->data[i - (cols + 1)].r - 2 * img->data[i - 1].r - img->data[i + cols - 1].r
                 + img->data[i - (cols - 1)].r + 2 * img->data[i + 1].r + img->data[i + cols + 1].r) >> 3;
    int grad_y = (img->data[i - (cols + 1)].r + 2 * img->data[i - cols].r + img->data[i - (cols - 1)].r
                - img->data[i + cols - 1].r - 2 * img->data[i + cols].r - img->data[i + cols + 1].r) >> 3;
    // get norm of gradient
    uint8_t grad = clamp(round(sqrt(grad_x * grad_x + grad_y * grad_y)), 0, 255);
    return grad;
}

/* gradient
 * Compute the gradient of an input image and save its magnitude as an image.
 * Return 0 if successful.
 */
int gradient(Image *img) {
    grayscale(img);
    const size_t cols = img->cols;
    const size_t rows = img->rows;
    const size_t img_data_length = rows * cols;
    uint8_t grad;
    // have to create new data because working on the same array
    // will mess up the gradient calculation
    Pixel *data = (Pixel *)malloc(sizeof(Pixel) * cols * rows);
    if (data == NULL) {
        fprintf(stderr, "Memory allocation failed.\n");
        return 8;
    }
    // set max_grad to 0 because all the grad values are positive
    uint8_t max_grad = 0;
    // iterate through image array and assign pixel values
    for (size_t i = 0; i < img_data_length; ++i, ++data) {
        if (i < cols || i >= cols * (rows - 1) || i%cols == 0 || i%cols == cols - 1) {
            // set pixel on edges to black
            data->r = data->g = data->b = 0;
        } else {
            // set pixel to gradient value
            grad = computeGrad(img, cols, i);
            max_grad = imax(max_grad, grad);
            data->r = data->g = data->b = grad;
        }
    }
    // find the value to scale each pixel by so the max is 255
    float scale = 255.0 / max_grad;
    // reset data pointer to point to beginning of data
    data -= img_data_length;
    for (size_t i = 0; i < img_data_length; ++i, ++data) {
        data->r = data->g = data->b = clamp(round(scale * data->r), 0, 255);
    }
    free(img->data);
    img->data = data - img_data_length;
    return 0;
}

/* computeEnergy
 * Fill energy with each pixel's gradient magnitude, |g_x| + |g_y|, from the
 * same Sobel kernels gradient() uses. Unlike gradient(), border pixels get a
 * real value: a neighbor that would fall outside the image is replaced by the
 * nearest pixel inside it. With borders at 0 the cheapest seam would always run
 * down the first or last column, and carving would just crop the image.
 */
static void computeEnergy(const uint8_t *gray, int rows, int cols, int *energy) {
    for (int i = 0; i < rows; i++) {
        const uint8_t *up = gray + imax(i - 1, 0) * cols;
        const uint8_t *mid = gray + i * cols;
        const uint8_t *down = gray + imin(i + 1, rows - 1) * cols;
        for (int j = 0; j < cols; j++) {
            const int l = imax(j - 1, 0);
            const int r = imin(j + 1, cols - 1);
            const int grad_x = (up[r] + 2 * mid[r] + down[r]) - (up[l] + 2 * mid[l] + down[l]);
            const int grad_y = (up[l] + 2 * up[j] + up[r]) - (down[l] + 2 * down[j] + down[r]);
            energy[i * cols + j] = abs(grad_x) + abs(grad_y);
        }
    }
}

/* cheapestAbove
 * Of the up-to-three entries of row at columns j - 1, j and j + 1, return the
 * column of the smallest. Ties go to j, then j - 1.
 */
static int cheapestAbove(const int *row, int cols, int j) {
    int best = j;
    if (j > 0 && row[j - 1] < row[best]) { best = j - 1; }
    if (j + 1 < cols && row[j + 1] < row[best]) { best = j + 1; }
    return best;
}

/* accumulateCost
 * The dynamic programming step. Turn the energy map, in place, into a cost map
 * where cost(i, j) is the total energy of the cheapest seam that starts
 * anywhere in the top row and ends at pixel (i, j):
 *     cost(0, j) = energy(0, j)
 *     cost(i, j) = energy(i, j) + min(cost(i-1, j-1), cost(i-1, j), cost(i-1, j+1))
 * Row i depends only on row i - 1, so one pass from top to bottom fills it.
 */
static void accumulateCost(int *cost, int rows, int cols) {
    for (int i = 1; i < rows; i++) {
        const int *above = cost + (i - 1) * cols;
        int *row = cost + i * cols;
        for (int j = 0; j < cols; j++) {
            row[j] += above[cheapestAbove(above, cols, j)];
        }
    }
}

/* findSeam
 * Store in seam[i] the column of the least-energy seam in row i. The seam ends
 * at the cheapest pixel of the bottom row; from there, walk back up to the
 * upper neighbor each cost was built from.
 */
static void findSeam(const int *cost, int rows, int cols, int *seam) {
    const int *bottom = cost + (rows - 1) * cols;
    int best = 0;
    for (int j = 1; j < cols; j++) {
        if (bottom[j] < bottom[best]) { best = j; }
    }
    seam[rows - 1] = best;
    for (int i = rows - 1; i > 0; i--) {
        seam[i - 1] = cheapestAbove(cost + (i - 1) * cols, cols, seam[i]);
    }
}

/* removeSeam
 * Delete the element at column seam[i] from each row i of a row-major buffer
 * of elem_size-byte elements with cols columns, packing it to cols - 1 columns.
 * Works in place: rows only move toward the front, and row i is written to
 * memory that ends before row i + 1 begins.
 */
static void removeSeam(void *buf, size_t elem_size, int rows, int cols, const int *seam) {
    unsigned char *bytes = buf;
    unsigned char *dst = bytes;
    for (int i = 0; i < rows; i++) {
        const unsigned char *src = bytes + (size_t) i * cols * elem_size;
        const size_t left = (size_t) seam[i] * elem_size;
        const size_t right = (size_t) (cols - seam[i] - 1) * elem_size;
        memmove(dst, src, left);
        dst += left;
        memmove(dst, src + left + elem_size, right);
        dst += right;
    }
}

/* carveSeams
 * Remove num_seams vertical seams from img, one at a time. Each pass finds the
 * connected top-to-bottom path of least total energy and deletes it. Energy is
 * then recomputed, since removing a seam brings new pixels side by side.
 * Return 0 if successful
 */
static int carveSeams(Image *img, int num_seams) {
    if (num_seams <= 0) {
        return 0;
    }
    const int rows = img->rows;
    const size_t img_data_length = (size_t) rows * img->cols;
    // buffers are sized for the starting width and reused as the image narrows
    uint8_t *gray = malloc(img_data_length);
    int *cost = malloc(sizeof(int) * img_data_length);
    int *seam = malloc(sizeof(int) * rows);
    if (gray == NULL || cost == NULL || seam == NULL) {
        fprintf(stderr, "Memory allocation failed.\n");
        free(gray);
        free(cost);
        free(seam);
        return 8;
    }
    // energy is measured on brightness; the gray copy loses each seam too,
    // so it is computed only once
    for (size_t i = 0; i < img_data_length; i++) {
        gray[i] = luma(img->data[i]);
    }
    for (int n = 0; n < num_seams; n++) {
        const int cols = img->cols;
        computeEnergy(gray, rows, cols, cost);
        accumulateCost(cost, rows, cols);
        findSeam(cost, rows, cols, seam);
        removeSeam(img->data, sizeof(Pixel), rows, cols, seam);
        removeSeam(gray, sizeof(uint8_t), rows, cols, seam);
        img->cols--;
    }
    free(gray);
    free(cost);
    free(seam);
    return 0;
}

/* seam
 * Content-aware resize by seam carving: shrink the image to scale_factor_col of
 * its width and scale_factor_row of its height by repeatedly removing the
 * least-noticeable seam. Rows are carved as columns of the transposed image.
 * Return 0 if successful.
 */
int seam(Image *img, float scale_factor_col, float scale_factor_row) {
    // instantiate integer status to check the status of helper functions
    int status;
    // initialize input and output image dimensions
    int input_rows = img->rows;
    int input_cols = img->cols;
    int output_rows = floor(scale_factor_row * input_rows);
    int output_cols = floor(scale_factor_col * input_cols);

    // set a baseline for output image dimensions
    if (output_rows < 2) { output_rows = 2; }
    if (output_cols < 2) { output_cols = 2; }

    // calculate number of seams to remove and remove them
    int num_row_seams = input_rows - output_rows;
    int num_col_seams = input_cols - output_cols;
    // return early after each step if operation is not successful
    // i.e. status is not 0
    status = carveSeams(img, num_col_seams);
    if (status != 0) {
        return status;
    }
    status = transpose(img);
    if (status != 0) {
        return status;
    }
    status = carveSeams(img, num_row_seams);
    if (status != 0) {
        return status;
    }
    status = transpose(img);
    if (status != 0) {
        return status;
    }
    return status;
}

/* blend
 * Blend two given images together. The output is as large as the larger of the
 * two in each dimension: where both images have a pixel they are mixed by alpha,
 * where only one does that pixel is copied, and where neither does it is black.
 * On success *img_blend points to a new image the caller must free.
 * Return 0 if successful
*/
int blend(Image *img_one, Image *img_two, Image **img_blend, float alpha) {
    *img_blend = NULL;
    if (alpha < 0 || alpha > 1) {
        fprintf(stderr, "alpha value must be in the range [0, 1]\n");
        return 1;
    }

    const int blend_img_cols = imax(img_one->cols, img_two->cols);
    const int blend_img_rows = imax(img_one->rows, img_two->rows);
    Image *out = NewImage(blend_img_rows, blend_img_cols);
    if (out == NULL) {
        fprintf(stderr, "Memory allocation failed.\n");
        return 8;
    }

    for (int i = 0; i < blend_img_rows; i++) {
        for (int j = 0; j < blend_img_cols; j++) {
            // check each image's own bounds separately: when one image is wider
            // and the other is taller, some pixels lie in neither image
            const int in_one = i < img_one->rows && j < img_one->cols;
            const int in_two = i < img_two->rows && j < img_two->cols;
            Pixel *dst = &out->data[i * blend_img_cols + j];
            if (in_one && in_two) {
                const Pixel p1 = img_one->data[i * img_one->cols + j];
                const Pixel p2 = img_two->data[i * img_two->cols + j];
                dst->r = p1.r * alpha + p2.r * (1 - alpha);
                dst->g = p1.g * alpha + p2.g * (1 - alpha);
                dst->b = p1.b * alpha + p2.b * (1 - alpha);
            } else if (in_one) {
                *dst = img_one->data[i * img_one->cols + j];
            } else if (in_two) {
                *dst = img_two->data[i * img_two->cols + j];
            } else {
                dst->r = dst->g = dst->b = 0;
            }
        }
    }

    *img_blend = out;
    return 0;
}

static int randInRange(int min, int max) {
    int rand_num = rand() % (max - min + 1) + min;
    return rand_num;
}

static void drawCircle(Point top_left, Point bottom_right, Point center, int radius, Image *og_img, Pixel *img_point_data) {
    int cols_len = og_img->cols;
    for (int i = top_left.x; i < bottom_right.x; i++) {
        for (int j = top_left.y; j < bottom_right.y; j++) {
            int x_len = abs(i - center.x);
            int y_len = abs(j - center.y);
            if (round(sqrt(x_len * x_len + y_len * y_len)) < radius) {
                img_point_data[j * cols_len + i] = og_img->data[center.y * cols_len + center.x];
            }
        }
    }
}

int pointilism(Image *img) {
    Pixel *img_point_data = malloc(img->cols * img->rows * sizeof(Pixel));
    // TODO: add support for custom background color
    // right now default to white for a canvas aesthetic
    for (int i = 0; i < img->cols * img->rows; i++) {
        img_point_data[i].r = 255;
        img_point_data[i].g = 255;
        img_point_data[i].b = 255;
    }
    int radius;
    for (int i = 0; i < img->rows; i++) {
        for (int j = 0; j < img->cols; j++) {
            int chance = randInRange(1, 100);
            if (chance == 69 || chance == 42 || chance == 28) {
                radius = randInRange(3, 10);
                Point top_left = {imax(j - radius, 0), imax(i - radius, 0)};
                struct _point bottom_right = {imin(j + radius, img->cols), imin(i + radius, img->rows)};
                struct _point center = {j, i};
                drawCircle(top_left, bottom_right, center, radius, img, img_point_data);
            }
        }
    }
    
    free(img->data);
    img->data = img_point_data;

    return 0;
}

static int findClosestPaletteColor(int old_pix_col) {
    return (old_pix_col < 128) ? 0 : 255;
}

int dither(Image *img) {
    grayscale(img);
    for (int i = 0; i < img->rows; i++) {
        for (int j = 0; j < img->cols; j++) {
            int idx = i * img->cols + j;
            int old_pix_col = img->data[idx].r;
            int new_pix_col = findClosestPaletteColor(old_pix_col);
            img->data[idx].r = new_pix_col;
            img->data[idx].g = new_pix_col;
            img->data[idx].b = new_pix_col;
            int quant_error = old_pix_col - new_pix_col;
            if (j + 1 < img->cols) {
                int idx = i * img->cols + (j + 1);
                img->data[idx].r = clamp(img->data[idx].r + round(quant_error * (7.0/16.0)), 0, 255);
                img->data[idx].g = clamp(img->data[idx].g + round(quant_error * (7.0/16.0)), 0, 255);
                img->data[idx].b = clamp(img->data[idx].b + round(quant_error * (7.0/16.0)), 0, 255);
            }
            if (i + 1 < img->rows) {
                int idx = (i + 1) * img->cols + j;
                img->data[idx].r = clamp(img->data[idx].r + round(quant_error * (5.0/16.0)), 0, 255);
                img->data[idx].g = clamp(img->data[idx].g + round(quant_error * (5.0/16.0)), 0, 255);
                img->data[idx].b = clamp(img->data[idx].b + round(quant_error * (5.0/16.0)), 0, 255);
                if (j - 1 >= 0) {
                    int idx = (i + 1) * img->cols + (j - 1);
                    img->data[idx].r = clamp(img->data[idx].r + round(quant_error * (3.0/16.0)), 0, 255);
                    img->data[idx].g = clamp(img->data[idx].g + round(quant_error * (3.0/16.0)), 0, 255);
                    img->data[idx].b = clamp(img->data[idx].b + round(quant_error * (3.0/16.0)), 0, 255);
                }
                if (j + 1 < img->cols) {
                    int idx = (i + 1) * img->cols + (j + 1);
                    img->data[idx].r = clamp(img->data[idx].r + round(quant_error * (1.0/16.0)), 0, 255);
                    img->data[idx].g = clamp(img->data[idx].g + round(quant_error * (1.0/16.0)), 0, 255);
                    img->data[idx].b = clamp(img->data[idx].b + round(quant_error * (1.0/16.0)), 0, 255);
                }
            }
        }
    }

    return 0;
}