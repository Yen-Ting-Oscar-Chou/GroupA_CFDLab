import numpy as np
import matplotlib.pyplot as plt

# Replace the filename with your actual file path
sor_initial = "sor_transformed_p_slice_20240706_092647.txt"
#sor_result_not_converged = "sor_transformed_p_slice_i_25_not_converged.txt"
sor_result_converged = "sor_transformed_p_slice_20240706_092823.txt"
fft_result_continuous = "fft_transformed_p_slice_20240707_174122.txt"
#fft_result_new = ""

# Load the data from the file
data0 = np.loadtxt(sor_initial)
#data1 = np.loadtxt(sor_result_not_converged)
data2 = np.loadtxt(sor_result_converged)
data4 = np.loadtxt(fft_result_continuous)
#data5 = np.loadtxt(fft_result_discrete)

# Create a line plot for each dataset
plt.plot(data0, marker='x', linestyle='-', color='black', label='sor p, tol = 1e-4')
#plt.plot(data1, marker='o', linestyle='-', color='brown', label='sor p not converged (100 iters)')
plt.plot(data2, marker='+', linestyle='--', color='blue', label='sor p, tol = 1e-6')
plt.plot(data4, marker='o', linestyle='-', color='green', label='fft p, continuous equation')
#plt.plot(data5, marker='s', linestyle='-', color='red', label='fft p, discrete equation')

# Add title, labels, and legend
#plt.title('Rayleigh-Bernard Pressure Slice Comparison, i = 1, j = [1, 50]')
plt.title('LidDrivenCavity Pressure Slice Comparison, first timestep, i = [1, 50], j = 50')

plt.xlabel('Index')
plt.ylabel('Pressure Value')
plt.grid(True)
plt.legend()

# Show the plot
plt.show()