import argparse,csv,hashlib,os,sys
from nekrs_file import NekrsFile

PROJECT_ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if PROJECT_ROOT not in sys.path:sys.path.insert(0,PROJECT_ROOT)
from third_party.experiment_launcher.py_codes.experiment_launcher import job_command_from_argv,submit_slurm_job
# 加--submit时提交成Slurm作业的资源、账户和日志位置
SLURM={"partition":"shared","cpus":1,"time":"00:15:00"}
SLURM_ACCOUNT="cis240669"
SLURM_LOG_PATH=os.path.join(PROJECT_ROOT,"results/end_to_end/slurm-%x-%j.out")
DEFAULT_OUTPUT_ROOT="/anvil/projects/x-cis240192/x-zjian1-in-cis240192/unstructured-data/direct_transfer"
DATASETS={
    "pb0":{"source":"/anvil/projects/x-cis240192/x-zjian1-in-cis240192/element-data/hyuan/pb0.f00001","fields":["UX","UY","UZ","P","T"]},
    "jicf0":{"source":"/anvil/projects/x-cis240192/x-zjian1-in-cis240192/element-data/viral-flamespeed/jicf0.f00000","fields":["UX","UY","UZ","P","S00"]},
}

def parse_args():
    parser=argparse.ArgumentParser(allow_abbrev=False)
    parser.add_argument("--dataset",choices=["all",*DATASETS],default="all")
    parser.add_argument("--output-root",default=DEFAULT_OUTPUT_ROOT)
    parser.add_argument("--overwrite",action="store_true")
    parser.add_argument("--dry-run",action="store_true")
    parser.add_argument("--submit",action="store_true",
                        help="当前机器上什么都不做，把去掉--submit的同一条命令提交成Slurm作业。日志写到results/end_to_end")
    return parser.parse_args()

# 每个field的字节数，以及每个field在文件中所在数据块的起点和它是块中第几个分量（标量为None）
def read_header(path):
    nekrs=NekrsFile(path)
    field_bytes=nekrs.element_num*nekrs.element_size*nekrs.word_size
    fields={name:(offset,None if component_num==1 else component_id) for name,(offset,component_num,component_id) in nekrs.block_offsets.items()}
    return {"field_bytes":field_bytes,"fields":fields}

def hash_file(path):
    digest=hashlib.sha256()
    with open(path,"rb") as input_file:
        while payload:=input_file.read(64*1024*1024):digest.update(payload)
    return digest.hexdigest()

def export_dataset(dataset_name,config,header,output_root,overwrite):
    fields=config["fields"]
    missing=[field for field in fields if field not in header["fields"]]
    if missing:raise RuntimeError(f"{config['source']}缺少field: {','.join(missing)}")
    first_offset=header["fields"][fields[0]][0]
    expected_offsets=[first_offset+index*header["field_bytes"] for index in range(len(fields))]
    actual_offsets=[header["fields"][field][0]+(header["fields"][field][1] or 0)*header["field_bytes"] for field in fields]
    if actual_offsets!=expected_offsets:raise RuntimeError(f"{config['source']}中的目标field不是连续存储")
    total_bytes=header["field_bytes"]*len(fields)
    output_directory=os.path.join(output_root,dataset_name)
    os.makedirs(output_directory,exist_ok=True)
    output_path=os.path.join(output_directory,f"{dataset_name}.bin")
    if os.path.exists(output_path) and not overwrite:
        if os.path.getsize(output_path)!=total_bytes:raise RuntimeError(f"{output_path}已存在但大小不正确，请使用--overwrite")
        return output_path,total_bytes,hash_file(output_path)
    temporary_path=output_path+".part"
    if os.path.exists(temporary_path):os.remove(temporary_path)
    digest=hashlib.sha256()
    remaining=total_bytes
    with open(config["source"],"rb") as input_file,open(temporary_path,"wb") as output_file:
        input_file.seek(first_offset)
        while remaining:
            payload=input_file.read(min(64*1024*1024,remaining))
            if not payload:raise RuntimeError(f"读取{config['source']}时提前到达文件末尾")
            output_file.write(payload)
            digest.update(payload)
            remaining-=len(payload)
    if os.path.getsize(temporary_path)!=total_bytes:raise RuntimeError(f"{temporary_path}大小不正确")
    os.replace(temporary_path,output_path)
    return output_path,total_bytes,digest.hexdigest()

def write_manifest(manifest):
    manifest_path=os.path.join(PROJECT_ROOT,"results","end_to_end","direct_transfer_manifest.csv")
    with open(manifest_path,"w",newline="") as output_file:
        writer=csv.DictWriter(output_file,fieldnames=["Dataset","Fields","Path","Bytes","SHA256"],lineterminator="\n")
        writer.writeheader()
        writer.writerows(manifest)
    print(manifest_path)

def main():
    args=parse_args()
    if args.submit:
        submit_slurm_job(job_command_from_argv(),SLURM,job_name="mrcz-direct-data",output_path=SLURM_LOG_PATH,account=SLURM_ACCOUNT)
        return
    selected=list(DATASETS) if args.dataset=="all" else [args.dataset]
    manifest=[]
    for dataset_name in selected:
        config=DATASETS[dataset_name]
        header=read_header(config["source"])
        total_bytes=header["field_bytes"]*len(config["fields"])
        print(f"{dataset_name}: 1 file containing {len(config['fields'])} fields, {total_bytes} bytes")
        if args.dry_run:continue
        output_path,total_bytes,digest=export_dataset(dataset_name,config,header,args.output_root,args.overwrite)
        manifest.append({"Dataset":dataset_name,"Fields":";".join(config["fields"]),"Path":output_path,"Bytes":total_bytes,"SHA256":digest})
        print(f"{output_path}: sha256={digest}")
    if not args.dry_run:write_manifest(manifest)

if __name__=="__main__":main()
