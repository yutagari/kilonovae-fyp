import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

katu_df = pd.read_csv('../csvs/photondatafirst.csv',names=['C1','C2'])

print(katu_df)


fig = plt.figure(figsize=(10,10))
ax = fig.add_subplot(111)
ax.plot(katu_df['C1'],katu_df['C2'])
ax.set(xlabel='C1',ylabel='C2')

ax.set_xscale('log')
ax.set_yscale('log')
plt.show()


