#pragma once

#include <array>
#include <set>
#include "mrcz.hpp"

namespace mrcz::detail
{
    // 一个预测目标使用的2--4个参考点及其Lagrange权重。
    // 一维插值时target和indices是一个方向上的节点编号，三维预测时是element内的C-order位置，沿element-index方向预测时是partition内的element编号。
    template<typename T>
    struct fdwz_stencil
    {
        uint32_t target=0;
        uint32_t point_num=0;
        uint32_t indices[4]={0,0,0,0};
        T weights[4]={0,0,0,0};
    };

    // 用区间两端left、right预测target，两侧还有已知点时再加上最近的外侧点：两侧都有时用4点，只有一侧时用3点，都没有时用2点。
    // 没有外侧点时调用方传outer_left==left、outer_right==right。coordinate(i)返回编号i的坐标，Lagrange权重按这些坐标计算。
    template<typename T,typename Coordinate>
    fdwz_stencil<T> fdwz_make_stencil(uint32_t target,uint32_t left,uint32_t right,uint32_t outer_left,uint32_t outer_right,Coordinate coordinate)
    {
        fdwz_stencil<T> stencil;
        stencil.target=target;
        if (outer_left!=left)
            stencil.indices[stencil.point_num++]=outer_left;
        stencil.indices[stencil.point_num++]=left;
        stencil.indices[stencil.point_num++]=right;
        if (outer_right!=right)
            stencil.indices[stencil.point_num++]=outer_right;
        for (uint32_t i=0;i<stencil.point_num;i++)
        {
            stencil.weights[i]=1;
            for (uint32_t j=0;j<stencil.point_num;j++)
                if (i!=j)
                    stencil.weights[i]*=T(coordinate(target)-coordinate(stencil.indices[j]))/T(coordinate(stencil.indices[i])-coordinate(stencil.indices[j]));
        }
        return stencil;
    }

    // 使用已经重构的element值和预计算stencil计算一个目标的预测值。
    template<typename T>
    inline T fdwz_predict_from_stencil(const T *element,const fdwz_stencil<T> &stencil)
    {
        T prediction=0;
        for(uint32_t i=0;i<stencil.point_num;i++)
            prediction+=stencil.weights[i]*element[stencil.indices[i]];
        return prediction;
    }

    // 一个坐标方向上的分层插值顺序。每一层把上一层的每个区间从最接近中点的节点分开，并预测这个节点。
    // mid_indices[level]是这一层的预测目标，left_indices/right_indices[level]是它们所在区间的两端，compressed_indices[level]是这一层开始时已经重构的节点。
    // 三个坐标方向分别生成hierarchy，之后再按照不同的维度顺序组合成三维预测plan。
    struct fdwz_axis_hierarchy
    {
        uint32_t n=1;
        vector<vector<uint32_t>> left_indices,right_indices,mid_indices,compressed_indices;
    };

    // x是用来决定分层顺序的节点坐标。长度为1的方向没有需要预测的节点。
    template<typename T>
    fdwz_axis_hierarchy fdwz_generate_hierarchy(const vector<T> &x)
    {
        fdwz_axis_hierarchy axis;
        axis.n=x.size();
        if (axis.n==1)
        {
            axis.compressed_indices.push_back({0});
            return axis;
        }
        axis.left_indices={{0}};
        axis.right_indices={{axis.n-1}};
        axis.compressed_indices={{0,axis.n-1}};
        while (true)
        {
            axis.mid_indices.push_back({});
            vector<uint32_t> new_left_indices,new_right_indices;
            for (uint32_t i=0;i<axis.left_indices.back().size();i++)
            {
                uint32_t left_index=axis.left_indices.back()[i],right_index=axis.right_indices.back()[i];
                if(right_index-left_index<=1)
                    continue;
                uint32_t mid_index=left_index+1;
                T ideal_mid_pos=(x[left_index]+x[right_index])/2;
                // GLL点在reference space中不均匀，因此根据reference-space坐标选择中点，而不是直接使用索引中点。
                for (uint32_t j=left_index+2;j<right_index;j++)
                    if (fabs(x[j]-ideal_mid_pos)<fabs(x[mid_index]-ideal_mid_pos))
                        mid_index=j;
                axis.mid_indices.back().push_back(mid_index);
                if (mid_index-left_index>1)
                    new_left_indices.push_back(left_index),new_right_indices.push_back(mid_index);
                if (right_index-mid_index>1)
                    new_left_indices.push_back(mid_index),new_right_indices.push_back(right_index);
            }
            if(axis.mid_indices.back().empty())
            {
                axis.mid_indices.pop_back();
                break;
            }
            set<uint32_t> temp_set;
            temp_set.insert(axis.compressed_indices.back().begin(),axis.compressed_indices.back().end());
            temp_set.insert(axis.mid_indices.back().begin(),axis.mid_indices.back().end());
            // 下一层只能引用角点和之前层级已经重构的点。
            axis.compressed_indices.push_back(vector<uint32_t>(temp_set.begin(),temp_set.end()));
            if (new_left_indices.size()==0)
                break;
            else
                axis.left_indices.push_back(new_left_indices),axis.right_indices.push_back(new_right_indices);
        }
        return axis;
    }

    // 为一维hierarchy的每个目标生成插值stencil。linear固定使用区间两端；cubic再加上两侧最近的已重构节点，边界处自动降为三点或两点插值。
    // x是计算Lagrange权重用的节点坐标，压缩和解压必须使用同一组确定性权重。
    template<typename T>
    vector<vector<fdwz_stencil<T>>> fdwz_generate_interpolation_stencils(const fdwz_axis_hierarchy &axis,const vector<T> &x,bool use_cubic)
    {
        vector<vector<fdwz_stencil<T>>> stencils(axis.mid_indices.size());
        for (uint32_t level=0;level<axis.mid_indices.size();level++)
            for (uint32_t interval_id=0;interval_id<axis.mid_indices[level].size();interval_id++)
            {
                uint32_t left_index=axis.left_indices[level][interval_id],right_index=axis.right_indices[level][interval_id];
                uint32_t outer_left=left_index,outer_right=right_index;
                if (use_cubic)
                    for (auto index:axis.compressed_indices[level])
                    {
                        if (index<left_index and (outer_left==left_index or index>outer_left))
                            outer_left=index;
                        if (index>right_index and (outer_right==right_index or index<outer_right))
                            outer_right=index;
                    }
                stencils[level].push_back(fdwz_make_stencil<T>(axis.mid_indices[level][interval_id],left_index,right_index,outer_left,outer_right,[&](uint32_t i){return x[i];}));
            }
        return stencils;
    }

    constexpr uint32_t fdwz_element_index_pivot_stride=256;

    // 沿一个partition中的element-index dimension生成以周期pivot分段的多层cubic预测顺序。
    template<typename T>
    vector<fdwz_stencil<T>> fdwz_generate_element_index_stencils(uint64_t element_num,uint32_t pivot_stride=fdwz_element_index_pivot_stride)
    {
        if(element_num<3)
            throw runtime_error("element-index预测至少需要3个element");
        if(element_num>numeric_limits<uint32_t>::max())
            throw runtime_error("单个partition的element数量超过element-index stencil索引范围");
        if(pivot_stride<2)
            throw runtime_error("element-index pivot间距至少为2");
        uint32_t n=element_num;
        vector<uint32_t> known_indices;
        for(uint64_t index=0;index<n;index+=pivot_stride)
            known_indices.push_back(uint32_t(index));
        if(known_indices.back()!=n-1)
            known_indices.push_back(n-1);
        vector<pair<uint32_t,uint32_t>> intervals;
        intervals.reserve(known_indices.size()-1);
        for(size_t index=1;index<known_indices.size();index++)
            if(known_indices[index]-known_indices[index-1]>1)
                intervals.push_back({known_indices[index-1],known_indices[index]});
        vector<fdwz_stencil<T>> stencils;
        stencils.reserve(n-known_indices.size());
        uint64_t pivot_num=known_indices.size();
        while(!intervals.empty())
        {
            vector<pair<uint32_t,uint32_t>> next_intervals;
            vector<uint32_t> mid_indices;
            mid_indices.reserve(intervals.size());
            for(auto [left_index,right_index]:intervals)
            {
                if(right_index-left_index<=1)
                    continue;
                uint32_t mid_index=left_index+(right_index-left_index)/2;
                mid_indices.push_back(mid_index);
                uint32_t outer_left=left_index,outer_right=right_index;
                auto left_position=lower_bound(known_indices.begin(),known_indices.end(),left_index);
                if(left_position!=known_indices.begin())
                    outer_left=*prev(left_position);
                auto right_position=upper_bound(known_indices.begin(),known_indices.end(),right_index);
                if(right_position!=known_indices.end())
                    outer_right=*right_position;
                stencils.push_back(fdwz_make_stencil<T>(mid_index,left_index,right_index,outer_left,outer_right,[](uint32_t i){return double(i);}));
                if(mid_index-left_index>1)
                    next_intervals.push_back({left_index,mid_index});
                if(right_index-mid_index>1)
                    next_intervals.push_back({mid_index,right_index});
            }
            vector<uint32_t> merged_indices;
            merged_indices.reserve(known_indices.size()+mid_indices.size());
            merge(known_indices.begin(),known_indices.end(),mid_indices.begin(),mid_indices.end(),back_inserter(merged_indices));
            known_indices=move(merged_indices);
            intervals=move(next_intervals);
        }
        if(stencils.size()!=n-pivot_num)
            throw runtime_error("element-index prediction stencil数量错误");
        return stencils;
    }

    // 返回一个element中所有不重复角点的C-order线性位置。
    inline vector<uint32_t> fdwz_generate_corner_positions(uint32_t n0,uint32_t n1,uint32_t n2)
    {
        // 长度为1的维度只有一个端点，因此1D/2D退化element不会生成重复角点。
        vector<uint32_t> indices0=n0==1?vector<uint32_t>{0}:vector<uint32_t>{0,n0-1};
        vector<uint32_t> indices1=n1==1?vector<uint32_t>{0}:vector<uint32_t>{0,n1-1};
        vector<uint32_t> indices2=n2==1?vector<uint32_t>{0}:vector<uint32_t>{0,n2-1};
        vector<uint32_t> positions;
        for (auto i0:indices0)
            for (auto i1:indices1)
                for (auto i2:indices2)
                    positions.push_back(i0*n1*n2+i1*n2+i2);
        return positions;
    }

    // 按指定维度顺序把三个一维hierarchy展开为覆盖所有非角点的三维预测序列。
    template<typename T>
    vector<fdwz_stencil<T>> fdwz_generate_prediction_stencils(const array<fdwz_axis_hierarchy,3> &axes,const array<vector<vector<fdwz_stencil<T>>>,3> &interpolation_stencils,
        const vector<uint32_t> &dimension_order,vector<uint32_t> &level_offsets)
    {
        array<uint32_t,3> strides={axes[1].n*axes[2].n,axes[2].n,1};
        uint32_t max_level=max({axes[0].mid_indices.size(),axes[1].mid_indices.size(),axes[2].mid_indices.size()});
        // 每个全局level依次推进三个维度。dimension_order决定同一level内哪个方向先产生可供后续方向引用的新点。
        vector<fdwz_stencil<T>> stencils;
        level_offsets={0};
        array<uint32_t,3> levels={0,0,0};
        for (uint32_t level=0;level<max_level;level++)
        {
            for (auto dimension:dimension_order)
            {
                if (levels[dimension]>=axes[dimension].mid_indices.size())
                    continue;
                // 当前方向遍历这一层的插值区间，另外两个方向遍历已经重构的节点。三重循环总是按0、1、2方向嵌套，stencil顺序因此固定。
                array<vector<uint32_t>,3> loop_values;
                for (uint32_t d=0;d<3;d++)
                {
                    if (d==dimension)
                    {
                        loop_values[d].resize(axes[d].mid_indices[levels[d]].size());
                        iota(loop_values[d].begin(),loop_values[d].end(),0);
                    }
                    else
                        loop_values[d]=axes[d].compressed_indices[levels[d]];
                }
                for (auto v0:loop_values[0])
                    for (auto v1:loop_values[1])
                        for (auto v2:loop_values[2])
                        {
                            array<uint32_t,3> v={v0,v1,v2};
                            auto &line_stencil=interpolation_stencils[dimension][levels[dimension]][v[dimension]];
                            v[dimension]=0;
                            uint32_t pos_base=v[0]*strides[0]+v[1]*strides[1]+v[2]*strides[2];
                            fdwz_stencil<T> stencil;
                            stencil.target=pos_base+line_stencil.target*strides[dimension];
                            stencil.point_num=line_stencil.point_num;
                            for (uint32_t i=0;i<stencil.point_num;i++)
                                stencil.indices[i]=pos_base+line_stencil.indices[i]*strides[dimension],stencil.weights[i]=line_stencil.weights[i];
                            stencils.push_back(stencil);
                        }
                levels[dimension]++;
            }
            level_offsets.push_back(stencils.size());
        }
        // plan必须恰好覆盖所有非角点，并且每个target只能出现一次；后面的residual_id依赖这个顺序。
        uint32_t n012=axes[0].n*axes[1].n*axes[2].n;
        vector<uint32_t> corner_positions=fdwz_generate_corner_positions(axes[0].n,axes[1].n,axes[2].n);
        if (stencils.size()!=n012-corner_positions.size())
            throw runtime_error("FDWZ prediction stencil数量错误");
        vector<bool> seen(n012,false);
        for (auto position:corner_positions)
            seen[position]=true;
        for (auto &stencil:stencils)
        {
            if (stencil.target>=n012 or seen[stencil.target])
                throw runtime_error("FDWZ prediction stencil target重复、越界或指向角点");
            seen[stencil.target]=true;
        }
        return stencils;
    }

    // 一种维度顺序下的完整预测序列和预测层边界。
    template<typename T>
    struct fdwz_prediction_plan
    {
        // level_offsets既描述预测层边界，也用于把不同层的residual QB分配给多棵Huffman tree。
        vector<uint32_t> level_offsets;
        vector<fdwz_stencil<T>> stencils;
    };

    // 返回三维坐标方向的全部六种执行顺序。
    inline vector<vector<uint32_t>> fdwz_all_dimension_orders()
    {
        return {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    }

    // 每个partition的bitstream首字节记录它用的维度顺序。正式压缩用cubic plan，写order_id+fdwz_cubic_plan_id_offset（0到5留给linear plan，正式压缩不用）。
    // 采样评估时写order_id|fdwz_sampling_plan_id_flag，只是为了让评估出的压缩大小也包含这个字节。
    constexpr unsigned char fdwz_cubic_plan_id_offset=6;
    constexpr unsigned char fdwz_sampling_plan_id_flag=0x80;

    // Huffman tree分组：只有一棵tree时，每个element的角点和全部residual依次存在这棵tree里。
    // 多棵tree时，tree0存角点，中间每棵tree存一个预测层，最后一棵存剩下的所有层。返回各组residual_id的边界，只有一棵tree时为空。
    inline vector<uint32_t> fdwz_residual_group_offsets(const vector<uint32_t> &level_offsets,uint32_t residual_num,uint32_t tree_num)
    {
        if (tree_num<1 or tree_num>5)
            throw runtime_error("FDWZ Huffman tree数量必须为1、2、3、4或5");
        vector<uint32_t> offsets;
        if (tree_num==1)
            return offsets;
        if (level_offsets.size()<tree_num)
            throw runtime_error("FDWZ Huffman tree数量超过当前element的角点和预测层总数");
        offsets.push_back(0);
        for (uint32_t level=1;level<tree_num-1;level++)
            offsets.push_back(level_offsets[level]);
        offsets.push_back(residual_num);
        return offsets;
    }

    // 一个field的FDWZ结构：角点位置、6种维度顺序的预测plan，以及QB如何分给各棵Huffman tree。
    // 只依赖element shape、reference-space GLL坐标和Huffman tree数量，压缩端和解压端用相同参数构造，得到相同结构。
    template<typename T>
    struct fdwz_layout
    {
        uint32_t n012=0,corner_num=0,residual_num=0,huffman_tree_num=0;
        vector<uint32_t> corner_positions;
        vector<fdwz_prediction_plan<T>> linear_plans,cubic_plans; // linear plans只在压缩端选择维度顺序时使用
        vector<uint32_t> residual_group_offsets;
        array<uint32_t,5> tree_value_num{}; // 一个element中各棵tree的值数

        // 一个partition的QB按tree连续存放，返回各棵tree的起点
        array<uint64_t,6> tree_offsets(uint64_t element_num) const
        {
            array<uint64_t,6> offsets{};
            for(uint32_t tree_id=0;tree_id<huffman_tree_num;tree_id++)
                offsets[tree_id+1]=offsets[tree_id]+tree_value_num[tree_id]*element_num;
            return offsets;
        }
    };

    // use_gll_weights/use_gll_order为false时，插值权重/分层顺序改用均匀坐标，用于消融实验。huffman_tree_num为0时自动选择，最多5棵。
    template<typename T>
    fdwz_layout<T> fdwz_build_layout(const vector<vector<T>> &x,bool include_linear_plans,uint32_t huffman_tree_num,bool use_gll_weights=true,bool use_gll_order=true)
    {
        fdwz_layout<T> layout;
        array<fdwz_axis_hierarchy,3> axes;
        array<vector<T>,3> weight_x;
        for (uint32_t dim=0;dim<3;dim++)
        {
            vector<T> uniform(x[dim].size());
            iota(uniform.begin(),uniform.end(),T(0));
            axes[dim]=fdwz_generate_hierarchy(use_gll_order?x[dim]:uniform);
            weight_x[dim]=use_gll_weights?x[dim]:uniform;
        }
        layout.corner_positions=fdwz_generate_corner_positions(axes[0].n,axes[1].n,axes[2].n);
        layout.n012=axes[0].n*axes[1].n*axes[2].n;
        layout.corner_num=layout.corner_positions.size();
        layout.residual_num=layout.n012-layout.corner_num;
        auto build_plans=[&](bool use_cubic)
        {
            array<vector<vector<fdwz_stencil<T>>>,3> interpolation_stencils;
            for (uint32_t dim=0;dim<3;dim++)
                interpolation_stencils[dim]=fdwz_generate_interpolation_stencils(axes[dim],weight_x[dim],use_cubic);
            vector<fdwz_prediction_plan<T>> plans;
            for(const auto &order:fdwz_all_dimension_orders())
            {
                fdwz_prediction_plan<T> plan;
                plan.stencils=fdwz_generate_prediction_stencils(axes,interpolation_stencils,order,plan.level_offsets);
                if(!plans.empty() and plan.level_offsets!=plans[0].level_offsets)
                    throw runtime_error("FDWZ不同维度顺序的预测层结构不一致");
                plans.push_back(move(plan));
            }
            return plans;
        };
        if(include_linear_plans)
            layout.linear_plans=build_plans(false);
        layout.cubic_plans=build_plans(true);
        auto &level_offsets=layout.cubic_plans[0].level_offsets;
        if(include_linear_plans and layout.linear_plans[0].level_offsets!=level_offsets)
            throw runtime_error("FDWZ linear和cubic plans的预测层结构不一致");

        layout.huffman_tree_num=huffman_tree_num==0?min<uint32_t>(5,level_offsets.size()):huffman_tree_num;
        layout.residual_group_offsets=fdwz_residual_group_offsets(level_offsets,layout.residual_num,layout.huffman_tree_num);
        if (layout.huffman_tree_num==1)
            layout.tree_value_num[0]=layout.n012;
        else
        {
            layout.tree_value_num[0]=layout.corner_num;
            for (uint32_t group_id=0;group_id+1<layout.residual_group_offsets.size();group_id++)
                layout.tree_value_num[group_id+1]=layout.residual_group_offsets[group_id+1]-layout.residual_group_offsets[group_id];
        }
        return layout;
    }
}
