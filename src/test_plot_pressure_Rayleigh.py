import numpy as np
import matplotlib.pyplot as plt

# Replace the filename with your actual file path
sor_result_converged = "sor_transformed_p_slice_20240707_183528.txt"
fft_result_not_solved = "fft_transformed_p_slice_20240706_121539.txt"
# Load the data from the file
data1 = np.loadtxt(sor_result_converged)
data2 = np.loadtxt(fft_result_not_solved)

# Create a line plot for each dataset
plt.plot(data1, marker='o', linestyle='-', color='blue', label='sor p converged (ran until converged)')
plt.plot(data2, marker='d', linestyle='-', color='green', label='fft p')
# Add title, labels, and legend
plt.title('Rayleigh-Bernard Pressure Slice Comparison, i = [1, 40], j = 18')
plt.xlabel('Index')
plt.ylabel('Pressure Value')
#plt.ylim(-0.0001, 0.0001)
plt.grid(True)
plt.legend()
# Show the plot
plt.show()