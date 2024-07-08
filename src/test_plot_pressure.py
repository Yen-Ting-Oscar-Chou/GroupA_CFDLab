import numpy as np
import matplotlib.pyplot as plt

# Replace the filename with your actual file path
sor_initial = "sor_initial_rs_slice.txt"
sor_result_converged = "sor_transformed_p_slice_20240706_092823.txt"
fft_result_continuous = "fft_transformed_p_slice_20240707_174122.txt"

# Load the data from the file
data0 = np.loadtxt(sor_initial)
data1 = np.loadtxt(sor_result_converged)
data2 = np.loadtxt(fft_result_continuous)

# Create a line plot for each dataset
plt.plot(data0, marker='x', linestyle='-', color='black', label='sor rs')
plt.plot(data1, marker='+', linestyle='--', color='blue', label='sor p, tol = 1e-6')
plt.plot(data2, marker='o', linestyle='-', color='green', label='fft p, continuous equation')

# Add title, labels, and legend
plt.title('LidDrivenCavity Pressure Slice Comparison, first timestep, i = [1, 50], j = 50')

plt.xlabel('Index')
plt.ylabel('Pressure Value')
plt.grid(True)
plt.legend()

# Show the plot
plt.show()