import os,re,struct
import numpy as np

# 读取NekRS/Nek5000 field文件。文件结构：
#   1. 136字节header：前132字节是空格分隔的文本，后4字节是float32的6.54321，用来判断大小端
#   2. element编号表：每个element一个int32，是它的全局编号
#   3. 按header中的变量顺序依次存放各field。坐标X和速度U是矢量，按element交错存放：每个element先存全部x分量，再存y、z分量
#   4. 3D文件末尾可能还有每个element每个分量的最小值和最大值，这里不读
# 数据都用np.memmap按需读取，打开大文件不会把数据读进内存
class NekrsFile:
    def __init__(self,path):
        self.path=path
        with open(path,"rb") as input_file:
            raw_header=input_file.read(136)
        if len(raw_header)!=136:
            raise ValueError(f"{path}不足136字节，不是NekRS文件")
        terms=raw_header[:132].decode("latin-1").split()
        if len(terms)<12 or terms[0]!="#std":
            raise ValueError(f"无法识别{path}的NekRS header")
        if round(struct.unpack("<f",raw_header[132:136])[0],5)==6.54321:
            byte_order="<"
        elif round(struct.unpack(">f",raw_header[132:136])[0],5)==6.54321:
            byte_order=">"
        else:
            raise ValueError(f"无法判断{path}的大小端")
        self.word_size=int(terms[1])
        if self.word_size not in (4,8):
            raise ValueError(f"不支持的word size: {self.word_size}")
        self.dtype=np.dtype(np.float32 if self.word_size==4 else np.float64).newbyteorder(byte_order)
        nx,ny,nz=int(terms[2]),int(terms[3]),int(terms[4])
        self.element_shape=(nz,ny,nx) # C顺序，最后一维变化最快，与压缩器中的c_element_shape相同
        self.element_size=nx*ny*nz
        self.dimension=3 if nz>1 else 2
        self.element_num=int(terms[5]) # 本文件的element数，也是element编号表的长度
        self.global_element_num=int(terms[6]) # 全局element数，多文件输出时大于element_num
        self.time=float(terms[7])
        self.step=int(terms[8])
        self.variables=terms[11] # 例如"XUPTS02"
        # 登记每个field所在的数据块：block_offsets[field]=(数据块起点,块中分量数,field是第几个分量)
        self.fields=[]
        self.block_offsets={}
        offset=136+self.element_num*4
        block_bytes=self.element_num*self.element_size*self.word_size
        for names in self._field_blocks():
            for component_id,name in enumerate(names):
                self.fields.append(name)
                self.block_offsets[name]=(offset,len(names),component_id)
            offset+=block_bytes*len(names)
        self.data_end=offset
        if os.path.getsize(path)<self.data_end:
            raise ValueError(f"{path}的长度小于header描述的数据长度")

    # 按存放顺序返回各数据块中的field名，例如[["X","Y","Z"],["UX","UY","UZ"],["P"],["T"],["S00"],["S01"]]
    def _field_blocks(self):
        blocks=[]
        i=0
        while i<len(self.variables):
            code=self.variables[i]
            if code=="X":
                blocks.append(["X","Y","Z"][:self.dimension])
            elif code=="U":
                blocks.append(["UX","UY","UZ"][:self.dimension])
            elif code in ("P","T"):
                blocks.append([code])
            elif code=="S":
                match=re.match(r"S(\d{2})",self.variables[i:])
                if match is None:
                    raise ValueError(f"无法解析被动标量: {self.variables}")
                blocks+=[[f"S{scalar_id:02d}"] for scalar_id in range(int(match.group(1)))]
                i+=2
            else:
                raise ValueError(f"不支持的NekRS变量: {code}")
            i+=1
        return blocks

    # 每个element的全局编号
    def element_ids(self):
        return np.memmap(self.path,dtype=np.dtype(np.int32).newbyteorder(self.dtype.byteorder),mode="r",offset=136,shape=(self.element_num,))

    # 一个field的数据，形状为(element数,每个element的点数)
    def field(self,name):
        if name not in self.block_offsets:
            raise KeyError(f"{self.path}中没有field {name}，文件中的field为{self.fields}")
        offset,component_num,component_id=self.block_offsets[name]
        block=np.memmap(self.path,dtype=self.dtype,mode="r",offset=offset,shape=(self.element_num,component_num,self.element_size))
        return block[:,component_id,:]

    # 节点坐标，形状为(element数,每个element的点数,空间维数)
    def coordinates(self):
        if "X" not in self.block_offsets:
            raise ValueError(f"{self.path}中没有坐标")
        offset,component_num,_=self.block_offsets["X"]
        block=np.memmap(self.path,dtype=self.dtype,mode="r",offset=offset,shape=(self.element_num,component_num,self.element_size))
        return block.transpose(0,2,1)
