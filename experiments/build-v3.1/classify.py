from network import *
from pathlib import Path
import numpy as np,time
def classifier():
 return nn.Sequential(block(1,24),block(24,24),block(24,40,s=2),Res(40),block(40,64,s=2),Res(64),nn.Flatten(),nn.Dropout(.3),nn.Linear(64*27,20)).to('cuda',memory_format=t.channels_last_3d)
