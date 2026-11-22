import argparse,csv,glob,json,os,shlex,shutil
from third_party.get_max_cpus.py_codes.get_max_cpus import get_max_cpus
from third_party.run_command.run_command import run_command
from third_party.csv_tools.py_codes.write_csv_item import write_csv_item

project_root=os.path.dirname(os.path.abspath(__file__))
config_directory=os.path.join(project_root,"configs")

def load_json_tasks(json_path):
    with open(json_path,encoding="utf-8") as config_file:
        tasks=json.load(config_file)
    if not isinstance(tasks,list):
        raise TypeError("JSON顶层必须是task list")
    if not tasks:
        raise ValueError("JSON中没有task")
    if any(not isinstance(task,dict) for task in tasks):
        raise TypeError("JSON中的每个task必须是object")
    return tasks

def resolve_json_path(path_or_name):
    path_or_name=os.path.expanduser(path_or_name)
    if os.path.isabs(path_or_name) or os.path.dirname(path_or_name):
        json_path=os.path.abspath(path_or_name)
    else:
        config_filename=path_or_name if path_or_name.endswith(".json") else path_or_name+".json"
        json_path=os.path.join(config_directory,config_filename)
    if not os.path.isfile(json_path):
        raise FileNotFoundError(f"找不到JSON配置: {json_path}")
    return json_path

def remove_file_if_exists(path):
    if os.path.isfile(path):
        os.remove(path)

def cleanup_test_outputs(data_path,method,selected_fields=None):
    if selected_fields is None:
        compressed_paths=glob.glob(f"{glob.escape(data_path)}_*.{glob.escape(method)}")
    else:
        compressed_paths=[f"{data_path}_{field}.{method}" for field in selected_fields]
    for path in compressed_paths:
        remove_file_if_exists(path)
    remove_file_if_exists(f"{data_path}_header.mrcz")
    remove_file_if_exists(f"{data_path}_element_map.mrcz")
    remove_file_if_exists(f"{data_path}.{method}.bin")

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
# 返回{field:{"BR":...,"PSNR":...,"max_err":...,"max_err_ratio":...}}，max_err_ratio是最大误差除以绝对误差界
def parse_rate_distortion(output):
    results={}
    for line in lines_starting_with(output,"Field= "):
        values=parse_named_values("Field= "+line)
        if "BR" not in values or "PSNR" not in values:
            continue
        ratio_text=line.split("max_err=",1)[1].split("(",1)[1].split("%",1)[0]
        results[values["Field"]]={"BR":float(values["BR"]),"PSNR":float(values["PSNR"]),"max_err":float(values["max_err"]),"max_err_ratio":float(ratio_text)/100}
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

# MRCZ-ablation开启-analyze-mrcz-stream-sizes时打印"MRCZ stream bit rates: Field= P, coefficient= ..., residual= ..., separately compressed total= ..."
def parse_mrcz_stream_bitrates(output):
    stream_bitrates={}
    for line in lines_starting_with(output,"MRCZ stream bit rates: "):
        values=parse_named_values(line)
        stream_bitrates[values["Field"]]=(float(values["coefficient"]),float(values["residual"]),float(values["separately compressed total"]))
    return stream_bitrates

# FDWZ-ablation开启-analyze-fdwz-prediction-locality时打印pivot stride和每种预测方式的误差统计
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

def write_fdwz_prediction_locality(path,output,field,partition_num,selection_rel_eb):
    pivot_stride,results=parse_fdwz_prediction_locality(output)
    expected_methods=("element-local","element-index","shuffled-element-index")
    missing=[method for method in expected_methods if method not in results]
    if pivot_stride is None or missing:
        raise RuntimeError(f"未能解析FDWZ prediction locality结果: pivot_stride={pivot_stride},missing={missing}")
    os.makedirs(os.path.dirname(path) or ".",exist_ok=True)
    field_names=("method","field","partition_num","pivot_stride","selection_rel_eb","value_num","nrmse","nmae","entropy")
    with open(path,"w",newline="") as file_obj:
        writer=csv.DictWriter(file_obj,fieldnames=field_names,lineterminator="\n")
        writer.writeheader()
        for method in expected_methods:
            writer.writerow({"method":method,"field":field,"partition_num":partition_num,"pivot_stride":pivot_stride,"selection_rel_eb":selection_rel_eb,**results[method]})

def validate_parsed_fields(results,expected_fields,result_name,optional_fields=None):
    optional_fields=set() if optional_fields is None else set(optional_fields)
    missing_fields=[field for field in expected_fields if field not in results and field not in optional_fields]
    if missing_fields:
        raise RuntimeError(f"未能解析{result_name}: {','.join(missing_fields)}")

def add_extra_parameters(command_list,extra_parameters):
    for name,value in extra_parameters.items():
        option=name if name.startswith("-") else "-"+name
        if isinstance(value,bool):
            value=str(value).lower()
        command_list=[f"{command} {shlex.quote(option)} {shlex.quote(str(value))}" for command in command_list]
    return command_list

config_keys={"name","data_path","mesh_path","format","field_list","eb_mode","eb_list","method_list","max_cpus_list","partition_num","elements",
             "extra_parameters","csv_path","prediction_locality_csv_path","compression_only","trials","cleanup_after_each_test"}

# 读取JSON中的task，检查参数，把相对路径换成项目内的绝对路径。cleanup_override为True时所有task都在每次测试后删除临时文件，否则以config中的cleanup_after_each_test为准
def prepare_tasks(json_path,cleanup_override):
    required_keys=["name","data_path","format","field_list","eb_mode","eb_list","method_list","max_cpus_list"]
    prepared_tasks=[]
    for config in load_json_tasks(json_path):
        missing_keys=[key for key in required_keys if key not in config]
        if missing_keys:
            raise ValueError(f"task缺少参数: {','.join(missing_keys)}")
        unknown_keys=sorted(set(config)-config_keys)
        if unknown_keys:
            raise ValueError(f"{config['name']}有不认识的参数: {','.join(unknown_keys)}")
        if config["format"]=="mfem" and not config.get("mesh_path"):
            raise ValueError(f"{config['name']}使用MFEM格式但没有mesh_path")
        config=dict(config)
        if cleanup_override:
            config["cleanup_after_each_test"]=True
        for key in ("data_path","mesh_path","csv_path","prediction_locality_csv_path"):
            if config.get(key) is not None and not os.path.isabs(config[key]):
                config[key]=os.path.join(project_root,config[key])
        prepared_tasks.append(config)
    return prepared_tasks

# 编译并安装MFEM。generate_mfem_and_nektar_data.py也调用这个函数，两处使用同样的编译选项
def build_mfem(build_max_cpus,silent_build):
    mfem_source_path=os.path.join(project_root,"third_party/mfem")
    mfem_build_path=os.path.join(project_root,"build/mfem_build")
    mfem_install_path=os.path.join(project_root,"install/mfem_install")
    os.makedirs(mfem_build_path,exist_ok=True)
    if not os.path.exists(os.path.join(mfem_build_path,"CMakeCache.txt")):
        run_command(f"cmake -S \"{mfem_source_path}\" -B \"{mfem_build_path}\" -DCMAKE_INSTALL_PREFIX=\"{mfem_install_path}\" -DCMAKE_BUILD_TYPE=Release -DMFEM_ENABLE_TESTING=OFF -DMFEM_ENABLE_EXAMPLES=OFF -DMFEM_ENABLE_MINIAPPS=OFF",silent=silent_build)
    run_command(f"cmake --build {mfem_build_path} --parallel {build_max_cpus}",silent=silent_build)
    run_command(f"cmake --install {mfem_build_path}",silent=silent_build)

# formats是这次实验用到的数据格式。默认只编译NekRS格式，用到MFEM或Nektar++时才打开对应的编译开关。开关只打开不关闭，避免不同实验交替运行时反复重编
def build_project(build_max_cpus,silent_build,formats):
    # SPERR的CMakeLists无法由主项目直接安装，需要单独构建和安装。
    sperr_source_path=os.path.join(project_root,"third_party/sperr")
    sperr_build_path=os.path.join(project_root,"build/sperr_build")
    sperr_install_path=os.path.join(project_root,"install/sperr_install")
    os.makedirs(sperr_build_path,exist_ok=True)
    if not os.path.exists(os.path.join(sperr_build_path,"CMakeCache.txt")):
        run_command(f"cmake -S \"{sperr_source_path}\" -B \"{sperr_build_path}\" -DCMAKE_INSTALL_PREFIX=\"{sperr_install_path}\" -DBUILD_SHARED_LIBS=OFF",silent=silent_build)
    run_command(f"cmake --build {sperr_build_path} --parallel {build_max_cpus}",silent=silent_build)
    run_command(f"cmake --install {sperr_build_path}",silent=silent_build)
    if "mfem" in formats:
        build_mfem(build_max_cpus,silent_build)
    if shutil.which("protoc") is None:
        raise RuntimeError("构建MGARD前需要可用的protobuf和protoc；在Anvil上请先运行module load protobuf/3.11.4")
    mgard_source_path=os.path.join(project_root,"third_party/MGARD")
    mgard_build_path=os.path.join(project_root,"build/mgard_serial")
    mgard_install_path=os.path.join(project_root,"install/mgard_install")
    os.makedirs(mgard_build_path,exist_ok=True)
    if not os.path.exists(os.path.join(mgard_build_path,"CMakeCache.txt")):
        run_command(f"cmake -S \"{mgard_source_path}\" -B \"{mgard_build_path}\" -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=\"{mgard_install_path}\" -DMGARD_ENABLE_SERIAL=ON -DMGARD_ENABLE_OPENMP=OFF -DMGARD_ENABLE_CUDA=OFF -DMGARD_ENABLE_HIP=OFF -DMGARD_ENABLE_SYCL=OFF -DMGARD_ENABLE_MDR=OFF -DMGARD_ENABLE_UNSTRUCTURED=OFF -DMGARD_ENABLE_BENCHMARKS=OFF -DMGARD_ENABLE_DOCS=OFF -DBUILD_TESTING=OFF",silent=silent_build)
    run_command(f"cmake --build {mgard_build_path} --parallel {build_max_cpus}",silent=silent_build)
    run_command(f"cmake --install {mgard_build_path}",silent=silent_build)
    main_source_path=os.path.join(project_root,"c_codes")
    main_build_path=os.path.join(project_root,"build")
    main_install_path=os.path.join(project_root,"install")
    os.makedirs(main_build_path,exist_ok=True)
    format_options=("-DMRCZ_WITH_MFEM=ON " if "mfem" in formats else "")+("-DMRCZ_WITH_NEKTARPP=ON " if "nektar++" in formats else "")
    run_command(f"cmake -S \"{main_source_path}\" -B \"{main_build_path}\" {format_options}-DCMAKE_INSTALL_PREFIX=\"{main_install_path}\"",silent=silent_build)
    run_command(f"cmake --build {main_build_path} --parallel {build_max_cpus}",silent=silent_build)
    run_command(f"cmake --install {main_build_path}",silent=silent_build)

def run_experiment(json_path,build_before_test=True,build_max_cpus=None,silent_build=False,cleanup_override=False):
    prepared_tasks=prepare_tasks(json_path,cleanup_override)
    if build_before_test:
        build_project(get_max_cpus(8) if build_max_cpus is None else build_max_cpus,silent_build,{config["format"] for config in prepared_tasks})
    for config in prepared_tasks:
        task_name=config["name"]
        cleanup_after_each_test=config.get("cleanup_after_each_test",False)
        format=config["format"]
        data_path=config["data_path"]
        mesh_path=config.get("mesh_path")
        fields=config["field_list"]
        eb_mode=config["eb_mode"]
        eb_list=config["eb_list"]
        method_list=config["method_list"]
        max_cpus_list=config["max_cpus_list"]
        partition_num=config.get("partition_num")
        elements=config.get("elements")
        extra_parameters=config.get("extra_parameters") or {}
        csv_path=config.get("csv_path")
        prediction_locality_csv_path=config.get("prediction_locality_csv_path")
        compression_only=config.get("compression_only",False)
        trials=config.get("trials",1)
        if not isinstance(trials,int) or trials<=0:
            raise ValueError(f"{task_name}的trials必须是正整数")
        csv_file_prefix=data_path
        if csv_path is not None:
            os.makedirs(csv_path,exist_ok=True)
            csv_file_prefix=os.path.join(csv_path,os.path.basename(data_path))

        for method in method_list:
            for eb in eb_list:
                for max_cpus in max_cpus_list:
                    for trial in range(1,trials+1):
                        command_list=[os.path.join(project_root,"install/bin/mrcz_compress"),os.path.join(project_root,"install/bin/mrcz_decompress")]
                        if format in ["nekrs","nektar++"]:
                            command_list=[f"{shlex.quote(command)} -format {shlex.quote(format)} -i {shlex.quote(data_path)}" for command in command_list]
                        elif format=="mfem":
                            command_list=[f"{shlex.quote(command)} -format {shlex.quote(format)} -i {shlex.quote(data_path)} -mesh {shlex.quote(mesh_path)}" for command in command_list] # type: ignore
                        command_list=[f"{command} -M {shlex.quote(eb_mode)} {eb} -method {shlex.quote(method)}" for command in command_list]
                        command_list=[f"{command} -max-cpus {max_cpus}" for command in command_list]
                        if partition_num is not None:
                            command_list=[f"{command} -partition-num {partition_num}" for command in command_list]
                        if elements is not None:
                            command_list=[f"{command} -elements {shlex.quote(str(elements))}" for command in command_list]
                        if fields is not None:
                            fields_argument=shlex.quote("["+",".join(fields)+"]")
                            command_list=[f"{command} -fields {fields_argument}" for command in command_list] # type: ignore
                        command_list=add_extra_parameters(command_list,extra_parameters)
                        compression_output=run_command(command_list[0])
                        constant_fields={field for field in fields if f"Field {field} is compressed as constant:" in compression_output}
                        if prediction_locality_csv_path is not None:
                            if len(fields)!=1 or eb_mode!="REL":
                                raise ValueError("prediction locality CSV要求单个field和REL EB")
                            write_fdwz_prediction_locality(prediction_locality_csv_path,compression_output,fields[0],partition_num,eb)
                        if compression_only:
                            if cleanup_after_each_test:
                                cleanup_test_outputs(data_path,method,fields)
                            continue
                        decompression_output=run_command(command_list[1])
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
                            # 最大误差及它与误差界之比，用来检查不保证误差界的方法（例如Marin）超界多少
                            write_csv_item(rate_distortion_path,result_row,f"{csv_method_name}_Max_Error",result["max_err"])
                            write_csv_item(rate_distortion_path,result_row,f"{csv_method_name}_Max_Error_Ratio",result["max_err_ratio"])
                            if field in stream_bitrates:
                                coefficient_br,residual_br,separate_total_br=stream_bitrates[field]
                                write_csv_item(rate_distortion_path,result_row,f"{csv_method_name}_Coefficient_BR",coefficient_br)
                                write_csv_item(rate_distortion_path,result_row,f"{csv_method_name}_Residual_BR",residual_br)
                                write_csv_item(rate_distortion_path,result_row,f"{csv_method_name}_Separately_Compressed_BR",separate_total_br)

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
                            cleanup_test_outputs(data_path,method,fields)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description="运行configs目录中的MRCZ实验配置")
    parser.add_argument("json",help="configs中的JSON配置名称，或JSON文件路径")
    parser.add_argument("--skip-build",action="store_true",help="使用现有安装而不重新构建")
    parser.add_argument("--cleanup-after-each-test",action="store_true",help="所有task都在每次测试后删除压缩和解压临时文件；不加时以config中的cleanup_after_each_test为准")
    arguments=parser.parse_args()
    try:
        json_path=resolve_json_path(arguments.json)
    except FileNotFoundError as error:
        parser.error(str(error))
    run_experiment(json_path,build_before_test=not arguments.skip_build,cleanup_override=arguments.cleanup_after_each_test)
