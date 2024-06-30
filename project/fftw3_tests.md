### Using REDFT10 for forwards transform and REDFT01 for inverse transform:

## With grid of size_x = 32, size_y = 64,

The inverse transform, after proper normalization, sometimes will not yield the same original input value for some cells.

## Correct transformations: 

p(size_x, size_y), p(size_x - 1, size_y),  p(size_x - 2, size_y), p(size_x - 3, size_y), p(size_x - 4, size_y)
 
p(size_x, size_y - 1),

p(size_x - 2, size_y - 2), p(size_x - 4, size_y - 4)

## Incorrect transformations:

p(size_x - 4, size_y - 4) transforms wrong values in range 1e-3:

-0.00396409 transforms to -0.00654974
-2.2075e+14 transforms to -2.33705e+14

But transforms correctly in range 1e+43:
-1.29648e+43 transforms to 1.29648e+43

p(size_x - 8, size_y) transforms wrong values in range 1e-11:

5.07272e-11 transforms to 2.56321e-11

-14662.2 transforms to 520775

## Modifications:

Since I noticed that the values are only wrong for small values, I tried scaling the input by 1e+30,
then after the inversse transform, scaling it back by 1e-30.
I obtained different results, but the accuracy did not show significant improvement, and the residual seemed to be the same.