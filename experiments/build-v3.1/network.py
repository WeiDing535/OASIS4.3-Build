import torch as t
from torch import nn
import torch.nn.functional as F
def block(a,b,k=3,s=1):
 return nn.Sequential(nn.Conv3d(a,b,k,s,k//2,bias=False),nn.BatchNorm3d(b),nn.SiLU())
class Res(nn.Module):
 def __init__(self,n):
  super().__init__();self.f=nn.Sequential(block(n,n),block(n,n))
 def forward(self,x):return x+self.f(x)
class Net(nn.Module):
 def __init__(self):
  super().__init__()
  self.stem=nn.Sequential(block(1,24),Res(24),Res(24))
  self.deep=nn.Sequential(block(24,48,s=2),Res(48),Res(48),block(48,128,1))
  self.out=nn.Sequential(block(40,32),Res(32),block(32,40,1),nn.Conv3d(40,33,1))
 def forward(self,x):
  a=self.stem(x);b=self.deep(a)
  n,c,d,h,w=b.shape
  b=b.reshape(n,16,2,2,2,d,h,w).permute(0,1,5,2,6,3,7,4).reshape(n,16,d*2,h*2,w*2)
  return self.out(t.cat([a,b],1))
def model():return Net().to('cuda',memory_format=t.channels_last_3d)
