import numpy as np

# 六面体element的几何工具。element内n*n*n个点按C顺序编号，坐标数组形状为(n*n*n,3)或(n,n,n,3)

# 6个面分别由哪4个角点组成，数字是corner_point_ids返回的8个角点的序号
FACE_CORNERS=((0,1,2,3),(0,1,4,5),(0,2,4,6),(1,3,5,7),(2,3,6,7),(4,5,6,7))
# 每个面的法向是第几维，以及它在这一维的低端（0）还是高端（1）
FACE_AXIS_AND_SIDE=((0,0),(1,0),(2,0),(2,1),(1,1),(0,1))

# 8个角点在element内的点编号，顺序为000、001、010、011、100、101、110、111，三位数字依次表示第0、1、2维取低端还是高端
def corner_point_ids(n):
    return np.array([i*n*n*(n-1)+j*n*(n-1)+k*(n-1) for i in (0,1) for j in (0,1) for k in (0,1)],dtype=np.int64)

# 每个面的中心，用4个角点的平均值近似。corners形状为(...,8,3)，返回(...,6,3)
def face_centers(corners):
    return np.stack([np.mean(corners[...,list(face),:],axis=-2,dtype=np.float64) for face in FACE_CORNERS],axis=-2)

# 把面中心按tolerance取整成整数，两个element的面中心取整后相同，就认为它们共享这个面
def face_center_keys(centers,tolerance):
    return np.rint(centers/tolerance).astype(np.int64)

# n个GLL节点，在[-1,1]上从小到大排列
def gll_nodes(n):
    return np.concatenate(([-1.0],np.polynomial.legendre.Legendre.basis(n-1).deriv().roots(),[1.0]))
