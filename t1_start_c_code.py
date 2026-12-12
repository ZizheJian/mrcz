import argparse,csv,os,shutil
from third_party.get_max_cpus.py_codes.get_max_cpus import get_max_cpus
from third_party.run_command.run_command import run_command
from third_party.csv_tools.py_codes.write_csv_item import write_csv_item
from third_party.experiment_launcher.py_codes.experiment_launcher import cmake_build,cmake_install,job_command_from_argv,load_experiment_config,resolve_config_path,submit_slurm_job

project_root=os.path.dirname(os.path.abspath(__file__))
config_directory=os.path.join(project_root,"configs")
build_path=os.path.join(project_root,"build") # MRCZ的编译目录，不随config变化
slurm_account="cis240669" # config的slurm里没有写account时用这个账户
slurm_log_path=os.path.join(project_root,"results/slurm/%x-%j.out") # 作业日志，%x是作业名（config名），%j是作业号
# 作业里OpenMP线程的设置：线程数不随负载变化，每个线程固定在一个核上，线程尽量分散到不同的核
job_environment={"OMP_DYNAMIC":"false","OMP_PLACES":"cores","OMP_PROC_BIND":"spread"}

def remove_file_if_exists(path):
    if os.path.isfile(path):
        os.remove(path)

# 删掉一次测试的压缩文件、元数据文件和解压文件。compressed_prefix和decompressed_path就是传给程序的-z和-o
def cleanup_test_outputs(compressed_prefix,decompressed_path,method,fields):
    for field in fields:
        remove_file_if_exists(f"{compressed_prefix}_{field}.{method}")
    remove_file_if_exists(f"{compressed_prefix}_header.mrcz")
    remove_file_if_exists(f"{compressed_prefix}_element_map.mrcz")
    remove_file_if_exists(f"{compressed_prefix}_element_range.mrcz")
    remove_file_if_exists(decompressed_path)

def remove_ansi_color(text):
    return text.replace("\033[91m","").replace("\033[0m","")

# 程序输出中以prefix开头的行，去掉颜色控制符和prefix后依次返回
def lines_starting_with(output,prefix):
    for line in output.splitlines():
        line=remove_ansi_color(line).strip()
        if line.startswith(prefix):
            yield line[len(prefix):]

# 把"名字= 值, 名字= 值"形式的文字拆成字典，值只取第一个词。例如"max_err= 0.1 (5%), PSNR= 60 dB"得到{"max_err":"0.1","PSNR":"60"}
def parse_named_values(text):
    values={}
    for segment in text.split(","):
        if "=" not in segment:
            continue
        name,value=segment.split("=",1)
        words=value.split()
        if words:
            values[name.strip()]=words[0]
    return values

# 解压程序为每个field打印一行"Field= P, abs_eb= ..., BR= ..., max_err= ... (x%), ..., PSNR= ... dB"。
# 返回{field:{"BR":...,"PSNR":...,"max_err_ratio":...}}，max_err_ratio是最大误差除以绝对误差界，即括号里的百分比除以100
def parse_rate_distortion(output):
    results={}
    for line in lines_starting_with(output,"Field= "):
        values=parse_named_values("Field= "+line)
        # 吞吐量那一行也以"Field= "开头，没有BR和PSNR，跳过
        if "BR" not in values or "PSNR" not in values:
            continue
        ratio_text=line.split("max_err=",1)[1].split("(",1)[1].split("%",1)[0]
        results[values["Field"]]={"BR":float(values["BR"]),"PSNR":float(values["PSNR"]),"max_err_ratio":float(ratio_text)/100}
    return results

# 每个field一行"Field= P, compression bandwidth per cpu= ... MB/s"，task为compression或decompression
def parse_field_throughput(output,task):
    throughput={}
    for line in lines_starting_with(output,"Field= "):
        values=parse_named_values("Field= "+line)
        if f"{task} bandwidth per cpu" in values:
            throughput[values["Field"]]=float(values[f"{task} bandwidth per cpu"])
    return throughput

# C++程序会把请求的CPU数截到实际可用的数量，并打印"Max CPUs= N, partition num= M"
def parse_max_cpus(output):
    return {int(parse_named_values("Max CPUs= "+line)["Max CPUs"]) for line in lines_starting_with(output,"Max CPUs= ")}

# MRCZ-ablation开启-analyze-mrcz-stream-sizes时打印"MRCZ stream bit rates: Field= P, coefficient= ..., residual= ..., separately compressed total= ..."。
# 返回{field:{"Coefficient_BR":...,"Residual_BR":...,"Separately_Compressed_BR":...}}，键是CSV列名里方法名后面的部分
def parse_mrcz_stream_bitrates(output):
    stream_bitrates={}
    for line in lines_starting_with(output,"MRCZ stream bit rates: "):
        values=parse_named_values(line)
        stream_bitrates[values["Field"]]={"Coefficient_BR":float(values["coefficient"]),"Residual_BR":float(values["residual"]),"Separately_Compressed_BR":float(values["separately compressed total"])}
    return stream_bitrates

# 论文5.5节（Prediction Along the Element-Index Dimension）的表：比较三种预测方式，说明FDWZ只在element内部预测是对的。
# FDWZ-ablation开启-analyze-fdwz-prediction-locality时，压缩前用原始值对同一批目标点预测，目标是非pivot element中的非角点：
#   element-local是FDWZ自己在element内部的插值；
#   element-index沿element的存储顺序，用相邻element同一位置的值插值，每个partition里每隔pivot stride个element取一个pivot作为已知值；
#   shuffled-element-index先在partition内随机打乱element的顺序，再沿存储顺序插值，用来看存储顺序本身带有多少相关性。
# 程序先打印pivot stride，再为每种方式打印NRMSE、NMAE（都除以field的值域）、按2*abs_eb量化后的预测误差的熵和参与的值数
def parse_fdwz_prediction_locality(output):
    results={}
    pivot_stride=None
    for line in lines_starting_with(output,"FDWZ prediction locality: "):
        values=parse_named_values(line)
        if "element-index pivot stride" in values:
            pivot_stride=int(values["element-index pivot stride"])
        elif "method" in values:
            results[values["method"]]={"nrmse":float(values["NRMSE"]),"nmae":float(values["NMAE"]),"entropy":float(values["entropy"]),"value_num":int(values["value num"])}
    return pivot_stride,results

# 把三种预测方式的结果写成一张小表，每种方式一行。
# selection_rel_eb是这次运行的REL EB：element-local用FDWZ在这个EB下选出的预测顺序，熵也按这个EB量化。
# 每次调用都整个重写path，所以只能用于只运行一次的task，见load_config
def write_fdwz_prediction_locality(path,output,field,partition_num,selection_rel_eb):
    pivot_stride,results=parse_fdwz_prediction_locality(output)
    expected_methods=("element-local","element-index","shuffled-element-index")
    missing=[method for method in expected_methods if method not in results]
    if pivot_stride is None or missing:
        raise RuntimeError(f"未能解析FDWZ prediction locality结果: pivot_stride={pivot_stride},missing={missing}")
    os.makedirs(os.path.dirname(path),exist_ok=True)
    field_names=("method","field","partition_num","pivot_stride","selection_rel_eb","value_num","nrmse","nmae","entropy")
    with open(path,"w",newline="") as file_obj:
        writer=csv.DictWriter(file_obj,fieldnames=field_names,lineterminator="\n")
        writer.writeheader()
        for method in expected_methods:
            writer.writerow({"method":method,"field":field,"partition_num":partition_num,"pivot_stride":pivot_stride,"selection_rel_eb":selection_rel_eb,**results[method]})

def validate_parsed_fields(results,expected_fields,result_name,optional_fields=()):
    missing_fields=[field for field in expected_fields if field not in results and field not in optional_fields]
    if missing_fields:
        raise RuntimeError(f"未能解析{result_name}: {','.join(missing_fields)}")

# config中extra_parameters的每一项变成一个命令行选项：名字不带"-"，例如"transform"，传给程序时补上"-"。布尔值写成true或false
def extra_parameter_arguments(extra_parameters):
    arguments=[]
    for name,value in extra_parameters.items():
        arguments+=["-"+name,str(value).lower() if isinstance(value,bool) else value]
    return arguments

# compressed_dir：存放压缩文件和header、element map等元数据文件的文件夹，没写时是数据文件所在的文件夹。
#   t1把<compressed_dir>/<数据文件名>作为-z传给两个程序，程序再在后面加上_<field>.<方法>、_header.mrcz等后缀。
#   同时处理同一个数据文件的几个作业各用一个文件夹，文件才不会互相覆盖
# decompressed_dir：存放解压文件的文件夹，没写时和compressed_dir相同。
#   解压文件是<decompressed_dir>/<数据文件名>.<方法>.bin，作为-o传给解压程序
# prediction_locality_csv_path：写了时把三种预测方式的比较写到这个CSV，见parse_fdwz_prediction_locality。
# 需要用FDWZ-ablation，并在extra_parameters里打开analyze-fdwz-prediction-locality，否则程序不打印这些结果，写CSV时会报错
required_task_keys=("name","data_path","format","field_list","eb_mode","eb_list","method_list","max_cpus_list")
optional_task_keys=("mesh_path","partition_num","elements","extra_parameters","csv_dir","compressed_dir",
                    "decompressed_dir","prediction_locality_csv_path","compression_only","trials","cleanup_after_each_test")
path_task_keys=("data_path","mesh_path","csv_dir","compressed_dir","decompressed_dir","prediction_locality_csv_path")

# 读取config，检查参数，把相对路径换成项目内的绝对路径。
# 返回ExperimentConfig：
#   slurm是作业资源，没写时为None；
#   tasks是task列表，没写时为空列表；
#   install_dir是安装目录的绝对路径，没写时为项目根目录下的install
def load_config(config_path):
    config=load_experiment_config(config_path,required_keys=required_task_keys,optional_keys=optional_task_keys,
                                  path_keys=path_task_keys,project_root=project_root)
    for task in config.tasks:
        if task["format"]=="mfem" and not task.get("mesh_path"):
            raise ValueError(f"{task['name']}使用MFEM格式但没有mesh_path")
        trials=task.get("trials",1)
        if not isinstance(trials,int) or trials<=0:
            raise ValueError(f"{task['name']}的trials必须是正整数")
        # prediction locality测试的结果CSV每次运行都整个重写，所以这样的task只能运行一次。表里记的是REL EB，所以eb_mode必须是REL
        if task.get("prediction_locality_csv_path") is not None:
            for key in ("field_list","method_list","eb_list","max_cpus_list"):
                if len(task[key])!=1:
                    raise ValueError(f"{task['name']}写了prediction_locality_csv_path，{key}只能有一个值")
            if trials!=1:
                raise ValueError(f"{task['name']}写了prediction_locality_csv_path，trials只能为1")
            if task["eb_mode"]!="REL":
                raise ValueError(f"{task['name']}写了prediction_locality_csv_path，eb_mode必须是REL")
    return config

# 用CMake配置、编译并安装一个依赖库，三个路径都相对于项目根目录
def build_dependency(source_path,dependency_build_path,install_path,options,build_max_cpus,silent_build):
    run=lambda command:run_command(command,silent=silent_build)
    source_path=os.path.join(project_root,source_path)
    dependency_build_path=os.path.join(project_root,dependency_build_path)
    install_path=os.path.join(project_root,install_path)
    cmake_build(run,source_path,dependency_build_path,install_path,options,build_max_cpus)
    cmake_install(run,dependency_build_path,install_path)

# 编译并安装SPERR。SPERR的CMakeLists无法由主项目直接安装，需要单独构建和安装。
# SPERR默认编动态库，-DBUILD_SHARED_LIBS=OFF改成编静态库libSPERR.a，c_codes/CMakeLists.txt按这个路径链接
def build_sperr(build_max_cpus,silent_build):
    build_dependency("third_party/sperr","build/sperr_build","install/sperr_install",["-DBUILD_SHARED_LIBS=OFF"],
                     build_max_cpus,silent_build)

# 编译并安装MFEM。generate_mfem_and_nektar_data.py也调用这个函数，两处使用同样的编译选项。
# 编译选项：Release是编译优化；关掉测试（MFEM默认打开）；例子和miniapps默认就不编，这里也写明关掉
def build_mfem(build_max_cpus,silent_build):
    mfem_options=["-DCMAKE_BUILD_TYPE=Release","-DMFEM_ENABLE_TESTING=OFF","-DMFEM_ENABLE_EXAMPLES=OFF",
                  "-DMFEM_ENABLE_MINIAPPS=OFF"]
    build_dependency("third_party/mfem","build/mfem_build","install/mfem_install",mfem_options,build_max_cpus,
                     silent_build)

# 编译并安装MGARD。MGARD需要protobuf和protoc，在Anvil上要先运行module load protobuf/3.11.4。
# 编译选项：
#   Release是编译优化；
#   同时开SERIAL和OPENMP后端：默认用SERIAL，由MRCZ自己的OpenMP线程同时处理各个partition，每个线程里调用串行的MGARD；
#     -mgard-device openmp时改用OPENMP，逐个partition交给MGARD，由MGARD自己的OpenMP线程并行；
#   关掉CUDA、HIP、SYCL：不用GPU，也就不需要这些工具链；
#   关掉MDR和UNSTRUCTURED：MRCZ用不到这两个功能；
#   关掉BENCHMARKS、DOCS和BUILD_TESTING：不编基准测试、文档和测试。
# 除了MGARD_ENABLE_OPENMP和BUILD_TESTING（MGARD通过CTest默认打开），其余选项都和MGARD的默认值相同，写出来是为了不依赖默认值
def build_mgard(build_max_cpus,silent_build):
    if shutil.which("protoc") is None:
        raise RuntimeError("构建MGARD前需要可用的protobuf和protoc；在Anvil上请先运行module load protobuf/3.11.4")
    mgard_options=["-DCMAKE_BUILD_TYPE=Release","-DMGARD_ENABLE_SERIAL=ON","-DMGARD_ENABLE_OPENMP=ON",
                   "-DMGARD_ENABLE_CUDA=OFF","-DMGARD_ENABLE_HIP=OFF","-DMGARD_ENABLE_SYCL=OFF",
                   "-DMGARD_ENABLE_MDR=OFF","-DMGARD_ENABLE_UNSTRUCTURED=OFF","-DMGARD_ENABLE_BENCHMARKS=OFF",
                   "-DMGARD_ENABLE_DOCS=OFF","-DBUILD_TESTING=OFF"]
    build_dependency("third_party/MGARD","build/mgard_build","install/mgard_install",mgard_options,build_max_cpus,
                     silent_build)

# 把MRCZ编译到build，不安装。
# 配置时把默认安装目录设为install，所以直接运行cmake --install build时装到install；实验用的程序由安装这一步装到config的install_dir。
# 实验要测试三种格式，所以打开MFEM和Nektar++的编译开关，编出来的程序能读NekRS、MFEM和Nektar++
def build_mrcz(build_max_cpus,silent_build):
    run=lambda command:run_command(command,silent=silent_build)
    source_path=os.path.join(project_root,"c_codes")
    default_install_path=os.path.join(project_root,"install")
    format_options=["-DMRCZ_WITH_MFEM=ON","-DMRCZ_WITH_NEKTARPP=ON"]
    cmake_build(run,source_path,build_path,default_install_path,format_options,build_max_cpus)

# 编译这一步：编译并安装依赖库（装在install下的*_install里，MRCZ链接时要用），再把MRCZ编译到build
def build_project(build_max_cpus,silent_build):
    build_mgard(build_max_cpus,silent_build) # 先编MGARD，缺protoc时马上报错，不用等其他库编完
    build_sperr(build_max_cpus,silent_build)
    build_mfem(build_max_cpus,silent_build)
    build_mrcz(build_max_cpus,silent_build)

# 安装这一步：把build里的MRCZ装到install_dir，不管build里的程序是不是最新的
def install_project(install_dir,silent_build):
    cmake_install(lambda command:run_command(command,silent=silent_build),build_path,install_dir)

# 运行这一步：依次运行config中的task，使用install_dir/bin中的程序。config里没有task时什么都不做
def run_experiment(tasks,install_dir):
    if not tasks:
        return
    compress_path=os.path.join(install_dir,"bin/mrcz_compress")
    decompress_path=os.path.join(install_dir,"bin/mrcz_decompress")
    for path in (compress_path,decompress_path):
        if not os.path.isfile(path):
            raise FileNotFoundError(f"找不到{path}，请先编译并安装到这个目录")
    for task in tasks:
        task_name=task["name"]
        cleanup_after_each_test=task.get("cleanup_after_each_test",False)
        format=task["format"]
        data_path=task["data_path"]
        mesh_path=task.get("mesh_path")
        fields=task["field_list"]
        eb_mode=task["eb_mode"]
        eb_list=task["eb_list"]
        method_list=task["method_list"]
        max_cpus_list=task["max_cpus_list"]
        partition_num=task.get("partition_num")
        elements=task.get("elements")
        extra_parameters=task.get("extra_parameters") or {}
        csv_dir=task.get("csv_dir")
        data_name=os.path.basename(data_path)
        compressed_dir=task.get("compressed_dir",os.path.dirname(data_path))
        compressed_prefix=os.path.join(compressed_dir,data_name)
        decompressed_dir=task.get("decompressed_dir",compressed_dir)
        prediction_locality_csv_path=task.get("prediction_locality_csv_path")
        compression_only=task.get("compression_only",False)
        trials=task.get("trials",1)
        # 每个field的结果写到<前缀>_<field>.csv，吞吐量写到<前缀>_<field>_throughput.csv。
        # 前缀是csv_dir下以数据文件名命名的路径；没写csv_dir时就是数据文件本身的路径，CSV写在原始数据旁边
        csv_file_prefix=data_path
        if csv_dir is not None:
            os.makedirs(csv_dir,exist_ok=True)
            csv_file_prefix=os.path.join(csv_dir,data_name)

        for method in method_list:
            decompressed_path=os.path.join(decompressed_dir,f"{data_name}.{method}.bin")
            for eb in eb_list:
                for max_cpus in max_cpus_list:
                    for trial in range(1,trials+1):
                        # 压缩和解压程序使用同样的参数。run_command接受参数列表，数字和路径会自动转成字符串，不经过shell，也就不用处理引号
                        arguments=["-format",format,"-i",data_path]
                        if format=="mfem":
                            arguments+=["-mesh",mesh_path]
                        arguments+=["-M",eb_mode,eb,"-method",method,"-max-cpus",max_cpus]
                        if partition_num is not None:
                            arguments+=["-partition-num",partition_num]
                        if elements is not None:
                            arguments+=["-elements",elements]
                        arguments+=["-fields","["+",".join(fields)+"]","-z",compressed_prefix]
                        arguments+=extra_parameter_arguments(extra_parameters)
                        compression_output=run_command([compress_path]+arguments)
                        constant_fields={field for field in fields if f"Field {field} is compressed as constant:" in compression_output}
                        # 三种预测方式的比较只在压缩输出里
                        if prediction_locality_csv_path is not None:
                            write_fdwz_prediction_locality(prediction_locality_csv_path,compression_output,fields[0],partition_num,eb)
                        if compression_only:
                            if cleanup_after_each_test:
                                cleanup_test_outputs(compressed_prefix,decompressed_path,method,fields)
                            continue
                        decompression_output=run_command([decompress_path]+arguments+["-o",decompressed_path])
                        compression_throughput=parse_field_throughput(compression_output,"compression")
                        decompression_throughput=parse_field_throughput(decompression_output,"decompression")
                        stream_bitrates=parse_mrcz_stream_bitrates(compression_output)
                        rate_distortion=parse_rate_distortion(decompression_output)
                        result_context=f"{task_name}/{method}/EB={eb}/max_cpus={max_cpus}/trial={trial}"
                        max_cpus_values=parse_max_cpus(compression_output)|parse_max_cpus(decompression_output)
                        if len(max_cpus_values)!=1:
                            raise ValueError(f"{result_context}的输出里应当恰好有一种Max CPUs，实际为{sorted(max_cpus_values)}")
                        actual_max_cpus=max_cpus_values.pop()
                        if actual_max_cpus!=max_cpus:
                            print(f"警告: {result_context}请求了{max_cpus}个CPU，实际只用了{actual_max_cpus}个，CSV记录实际值")
                        validate_parsed_fields(compression_throughput,fields,f"{result_context}的compression throughput",constant_fields)
                        validate_parsed_fields(decompression_throughput,fields,f"{result_context}的decompression throughput",constant_fields)
                        validate_parsed_fields(rate_distortion,fields,f"{result_context}的rate-distortion results")
                        if extra_parameters.get("analyze-mrcz-stream-sizes"):
                            validate_parsed_fields(stream_bitrates,fields,f"{result_context}的MRCZ stream bit rates")
                        csv_method_name=method
                        for field,result in rate_distortion.items():
                            result_row={f"{eb_mode} EB":eb}
                            if trials>1:
                                result_row["Trial"]=trial
                            rate_distortion_path=f"{csv_file_prefix}_{field}.csv"
                            write_csv_item(rate_distortion_path,result_row,f"{csv_method_name}_BR",result["BR"])
                            write_csv_item(rate_distortion_path,result_row,f"{csv_method_name}_PSNR",result["PSNR"])
                            # 最大误差与误差界之比，用来检查不保证误差界的方法（例如Marin）超界多少
                            write_csv_item(rate_distortion_path,result_row,f"{csv_method_name}_Max_Error_Ratio",result["max_err_ratio"])
                            for column,value in stream_bitrates.get(field,{}).items():
                                write_csv_item(rate_distortion_path,result_row,f"{csv_method_name}_{column}",value)

                            throughput_path=f"{csv_file_prefix}_{field}_throughput.csv"
                            throughput_row={**result_row,"Max CPUs":actual_max_cpus}
                            if partition_num is not None:
                                throughput_row["Partition Num"]=partition_num
                            if field in compression_throughput:
                                write_csv_item(throughput_path,throughput_row,
                                    f"{csv_method_name} Compression Throughput",compression_throughput[field])
                            if field in decompression_throughput:
                                write_csv_item(throughput_path,throughput_row,
                                    f"{csv_method_name} Decompression Throughput",decompression_throughput[field])
                        if cleanup_after_each_test:
                            cleanup_test_outputs(compressed_prefix,decompressed_path,method,fields)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description="默认依次编译、安装MRCZ，再运行configs目录中的实验配置，编译和安装都可以单独关掉",allow_abbrev=False)
    parser.add_argument("config",help="configs中的配置名称，或配置文件路径。")
    parser.add_argument("--no-build",action="store_true",help="不编译。默认编译并安装依赖库，再把MRCZ编译到build")
    parser.add_argument("--no-install",action="store_true",help="不安装。默认把build里的MRCZ装到config的install_dir，没写时装到install")
    parser.add_argument("--submit",action="store_true",help="当前机器上什么都不做，把去掉--submit的同一条命令按config中slurm的资源提交成Slurm作业。日志写到results/slurm")
    arguments=parser.parse_args()
    config_path=resolve_config_path(arguments.config,config_directory)
    config=load_config(config_path)
    if arguments.submit:
        if config.slurm is None:
            parser.error(f"{config_path}里没有slurm，不能提交作业。需要提交时，在config顶层加上\"slurm\":{{...}}")
        job_name=os.path.splitext(os.path.basename(config_path))[0]
        submit_slurm_job(job_command_from_argv(),config.slurm,job_name=job_name,output_path=slurm_log_path,
                         account=slurm_account,environment=job_environment)
    else:
        if not arguments.no_build:
            build_project(get_max_cpus(8),False)
        if not arguments.no_install:
            install_project(config.install_dir,False)
        run_experiment(config.tasks,config.install_dir)
