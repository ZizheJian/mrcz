# 功能：寻找并绘制三个两两共享面的非扁平NekRS element。
#
# 使用方法：
# 1. 修改data_path，使其指向包含坐标场的NekRS field文件。
# 2. 如果已经知道三个element ID，将它们写入selected_element_ids，程序会跳过搜索。
# 3. 如果需要重新搜索，将selected_element_ids设为None。程序顺序读取element，用量化后
#    的面心代表面，并在每加入一个element后检查是否形成三角邻接关系，找到后立即停止。
#    面心相同不一定严格表示两个面完全相同，因此应通过输出图人工确认搜索结果。
# 4. 运行python3 t2_find_three_irregular_elements.py。图片写入fig目录：three_elements_(a).html
#    显示三个element，three_elements_(b).html显示中间的element，three_elements_(c).html
#    显示黑色reference element。
#
# 资源估计：
# - 已指定element ID时使用np.memmap按需读取，通常1 CPU、2 GiB内存足够。
# - 自动搜索如果较早找到结果，通常8--16 GiB内存足够。
# - 如果必须检查接近全部约324万个element，Python面索引可能需要数十GiB内存，建议准备
#   约64 GiB。搜索是单进程的；Anvil shared分区可能为了满足内存请求自动连带分配更多
#   CPU，但这些额外CPU不会加速当前程序。

import os
import numpy as np
from plotly import graph_objects as go
from scipy.spatial import ConvexHull
from py_funcs.element_geometry import corner_point_ids,face_center_keys,face_centers,gll_nodes
from py_funcs.nekrs_file import NekrsFile

data_path="/anvil/projects/x-cis240192/x-zjian1-in-cis240192/element-data/viral-flamespeed/jicf0.f00000"
selected_element_ids=(1120084,1120235,1120242)
# 某一方向上4条棱都短于最长棱的flat_edge_ratio倍时，认为element在这个方向上被压扁了
flat_edge_ratio=0.1
# 面心取整的步长，取整后相同的两个面认为是同一个面。只在搜索时使用
face_center_tolerance=1e-8

# 12条棱按方向分成3组，数字是corner_point_ids返回的8个角点的序号
edge_groups=(((0,1),(2,3),(4,5),(6,7)),
             ((0,2),(1,3),(4,6),(5,7)),
             ((0,4),(1,5),(2,6),(3,7)))
# 画线框时依次连接的12条棱
wireframe_edges=((0,1),(1,3),(3,2),(2,0),
                 (4,5),(5,7),(7,6),(6,4),
                 (0,4),(1,5),(2,6),(3,7))

# 某一方向的4条棱都很短时，element在这个方向上被压扁，返回True
def element_is_flat(corners):
    edge_lengths=np.array([np.linalg.norm(corners[a]-corners[b]) for edge_group in edge_groups for a,b in edge_group])
    element_scale=np.max(edge_lengths)
    if element_scale==0:
        return True
    for group_id in range(3):
        if np.all(edge_lengths[group_id*4:(group_id+1)*4]<=flat_edge_ratio*element_scale):
            return True
    return False

# 顺序检查element，找到三个两两共享面的非扁平element后立即返回它们的编号
def find_three_adjacent_elements(coordinates,corner_ids):
    face_owners={}
    neighbors={}
    for element_id in range(len(coordinates)):
        corners=np.asarray(coordinates[element_id,corner_ids,:])
        if (element_id+1)%100000==0:
            print(f"已检查{element_id+1}个element")
        if element_is_flat(corners):
            continue
        neighbors[element_id]=set()
        for key in face_center_keys(face_centers(corners),face_center_tolerance):
            owners=face_owners.setdefault(tuple(key),[])
            for neighbor_id in owners:
                common_neighbors=neighbors[element_id]&neighbors[neighbor_id]
                if common_neighbors:
                    return tuple(sorted((element_id,neighbor_id,min(common_neighbors))))
                neighbors[element_id].add(neighbor_id)
                neighbors[neighbor_id].add(element_id)
            owners.append(element_id)
    return None

# 画一个element的线框，with_hull为True时再画半透明的凸包表示它的内部
def add_element_wireframe(fig,points,corner_ids,color,with_hull=False):
    if with_hull:
        triangles=ConvexHull(points).simplices
        fig.add_trace(go.Mesh3d(x=points[:,0],y=points[:,1],z=points[:,2],i=triangles[:,0],j=triangles[:,1],k=triangles[:,2],opacity=0.1,color=color,showscale=False))
    corners=points[corner_ids]
    xs,ys,zs=[],[],[]
    for a,b in wireframe_edges:
        xs+=[corners[a,0],corners[b,0],None]
        ys+=[corners[a,1],corners[b,1],None]
        zs+=[corners[a,2],corners[b,2],None]
    fig.add_trace(go.Scatter3d(x=xs,y=ys,z=zs,mode="lines",line=dict(color=color,width=6),showlegend=False))

# 去掉坐标轴和背景，只留下图形
def hide_axes(fig,camera_eye,aspect_mode):
    fig.update_layout(scene_camera=dict(eye=camera_eye),
        scene=dict(aspectmode=aspect_mode,xaxis=dict(visible=False),yaxis=dict(visible=False),zaxis=dict(visible=False),bgcolor="rgba(0,0,0,0)"),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        margin=dict(l=0,r=0,t=0,b=0)
    )

# 画element靠前的三个面上的点：最外一层不透明，往里两层越来越淡，再画出最外一层的网格线。points形状为(n,n,n,3)
def write_front_layers_figure(points,color,name,camera_eye,output_path):
    n=points.shape[0]
    fig=go.Figure()
    for depth,opacity in ((0,None),(1,0.2),(2,0.04)):
        layer=np.concatenate([points[depth,depth:,depth:].reshape(-1,3),points[depth+1:,depth,depth:].reshape(-1,3),points[depth+1:,depth+1:,depth].reshape(-1,3)],axis=0)
        fig.add_trace(go.Scatter3d(x=layer[:,0],y=layer[:,1],z=layer[:,2],opacity=opacity,
                                   mode="markers",name=name,marker=dict(size=2,color=color),showlegend=False))
    grid_lines=[]
    for dim in range(3):
        line_points=[]
        for i in range(n):
            line_points+=[points[0,0,i,dim],points[0,-1,i,dim],None]
        for i in range(n):
            line_points+=[points[0,i,0,dim],points[0,i,-1,dim],None]
        for i in range(n):
            line_points+=[points[0,i,0,dim],points[-1,i,0,dim],None]
        for i in range(n):
            line_points+=[points[0,0,i,dim],points[-1,0,i,dim],None]
        for i in range(n):
            line_points+=[points[i,0,0,dim],points[i,-1,0,dim],None]
        for i in range(n):
            line_points+=[points[i,0,0,dim],points[i,0,-1,dim],None]
        grid_lines.append(line_points)
    fig.add_trace(go.Scatter3d(x=grid_lines[0],y=grid_lines[1],z=grid_lines[2],mode="lines",line=dict(color=color,width=1),showlegend=False))
    hide_axes(fig,camera_eye,"data")
    fig.write_html(output_path)

nekrs=NekrsFile(data_path)
print(f"总共有{nekrs.element_num}个element")
if nekrs.dimension!=3 or len(set(nekrs.element_shape))!=1 or nekrs.element_shape[0]<4:
    raise ValueError(f"绘图要求3D element的三个维度相同且至少为4，实际为{nekrs.element_shape}")
coordinates=nekrs.coordinates() # (element数,每个element的点数,3)，按需读取所选element
n=nekrs.element_shape[0]
corner_ids=corner_point_ids(n)
if selected_element_ids is None:
    selected_element_ids=find_three_adjacent_elements(coordinates,corner_ids)
    if selected_element_ids is None:
        raise RuntimeError("没有找到三个两两共享面的非扁平element")
    print(f"找到三个两两共享面的非扁平element：{selected_element_ids}")
elif max(selected_element_ids)>=nekrs.element_num:
    raise IndexError(f"指定的element id超出范围[0,{nekrs.element_num})：{selected_element_ids}")
os.makedirs("fig",exist_ok=True)

######## 第一张图，三个element的线框和半透明内部 ########
fig=go.Figure()
for element_id,color in zip(selected_element_ids,("red","green","blue")):
    add_element_wireframe(fig,np.asarray(coordinates[element_id]),corner_ids,color,with_hull=True)
hide_axes(fig,dict(x=0.6,y=2,z=0.7),"auto")
fig.write_html("fig/three_elements_(a).html")

######## 第二张图，中间那个element靠前三个面上的点 ########
middle_element=np.asarray(coordinates[selected_element_ids[1]]).reshape(n,n,n,3)
write_front_layers_figure(middle_element,"green",f"element {selected_element_ids[1]}",dict(x=0.6,y=2,z=2),"fig/three_elements_(b).html")

######## 第三张图，用同样的方法画reference element ########
reference_nodes=gll_nodes(n)[::-1]
reference_element=np.stack(np.meshgrid(reference_nodes,reference_nodes,reference_nodes,indexing="ij"),axis=-1)
write_front_layers_figure(reference_element,"black","reference element",dict(x=1.5,y=2,z=1.5),"fig/three_elements_(c).html")
