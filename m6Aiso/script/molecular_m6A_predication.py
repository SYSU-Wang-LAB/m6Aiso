"""Run m6Aiso prediction from any working directory. Place in m6Aiso/script/."""
import argparse
import os
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

PACKAGE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PACKAGE.parent))


def args_make(parser):
    parser.add_argument('--model_path', default=str(PACKAGE / 'module/semi_model_7mer.times_over.epoch_0.pt'))
    parser.add_argument('--model_type', choices=('1d', '2d'), default='2d')
    parser.add_argument('--using_signal_filename', required=True)
    parser.add_argument('--predict_result_filename', required=True)
    parser.add_argument('--max_value_filename', default=str(PACKAGE / 'data/merge_max_value_list.txt'))
    parser.add_argument('--min_value_filename', default=str(PACKAGE / 'data/merge_min_value_list.txt'))
    parser.add_argument('--force', action='store_true', help='Replace an existing output only after success')
    return parser


if __name__ == '__main__':
    parser = args_make(argparse.ArgumentParser(description=__doc__))
    cli_args = parser.parse_args()

import numpy as np
import torch
import torch.backends.cudnn as cudnn
from torch.utils.data import DataLoader
from torch.autograd import Variable
from m6Aiso.utils.dataload_for_model_using import dataload_for_read_level_m6A_using_by_step
from m6Aiso.utils.dataload_for_model_using import Datamake_for_read_level_m6A_using
from m6Aiso.blocks.model import AttentionNet
from m6Aiso.blocks.model import Res1dNet
from m6Aiso.blocks.model import Res2dNet
class m6A_predication():
    def __init__(self,model_path,model_type,max_value_filename,min_value_filename):
        self.model_path = model_path
        self.model_type = model_type
        self.max_value_filename = max_value_filename
        self.min_value_filename = min_value_filename
        self.batch_size = 256
        self.colnames_list = []
        self.max_lines = 1000000

    def model_load_for_using(self):
        model = torch.load(self.model_path)
        model = model.cuda()
        model.eval()
        return model

    def data_load_for_using(self,signalfile):
        using_dataset,use_index2readname_dict,colnames_list,endType = dataload_for_read_level_m6A_using_by_step(
            usefile=signalfile,
            colnames_list=self.colnames_list,
            model_type=self.model_type,
            target_label=1,
            max_lines=self.max_lines,
            max_value_filename=self.max_value_filename,
            min_value_filename=self.min_value_filename
            )
        self.colnames_list = colnames_list
        using_data_loader = DataLoader(dataset=using_dataset,batch_size=self.batch_size,shuffle=False,drop_last=False)
        return using_data_loader,use_index2readname_dict,endType

    def pred_result_write(self,y_pred_list,index_using,use_index2sitename_dict,writefile):
        index_list = index_using.tolist()
        for i in range(len(index_list)):
            index_i = index_list[i][0]
            sitename_i = use_index2sitename_dict[index_i]
            y_pred_i = y_pred_list[i]
            str2write = "\t".join([sitename_i,str(y_pred_i)]) + "\n"
            writefile.write(str2write)

    def Predict_2d_model_using(self,model,using_loader,use_index2sitename_dict,writefile):
        for step,(input_using,motif_using,index_using,target_using) in enumerate(using_loader):
            input_using = input_using.transpose(3,2)
            motif_using = motif_using.transpose(2,1)
            input_using = Variable(input_using,requires_grad=False).cuda()
            motif_using = Variable(motif_using,requires_grad=False).cuda()
            target_using = Variable(target_using,requires_grad=False).cuda()
            y_pred_read,_ = model(value=input_using,motif=motif_using)
            y_pred_read = y_pred_read.view(-1)
            y_pred_list = y_pred_read.tolist()
            self.pred_result_write(
                y_pred_list=y_pred_list,
                index_using=index_using,
                use_index2sitename_dict=use_index2sitename_dict,
                writefile=writefile
                )

    def Predict_1d_model_using(self,model,using_loader,use_index2sitename_dict,writefile):
        for step,(input_using,motif_using,index_using,target_using) in enumerate(using_loader):
            input_using = input_using.transpose(2,1)
            motif_using = motif_using.transpose(2,1)
            input_using = Variable(input_using,requires_grad=False).cuda()
            motif_using = Variable(motif_using,requires_grad=False).cuda()
            target_using = Variable(target_using,requires_grad=False).cuda()
            y_pred_read,_ = model(value=input_using,motif=motif_using)
            y_pred_read = y_pred_read.view(-1)
            y_pred_list = y_pred_read.tolist()
            self.pred_result_write(
                y_pred_list=y_pred_list,
                index_using=index_using,
                use_index2sitename_dict=use_index2sitename_dict,
                writefile=writefile
                )


    def model_using(self,using_signal_filename,predict_result_filename):
        model = self.model_load_for_using()
        signalfile = using_signal_filename
        endType = True
        while endType == True:
            using_data_loader,use_index2readname_dict,endType_new = self.data_load_for_using(signalfile=signalfile)
            if self.model_type == "1d":
                self.Predict_1d_model_using(
                    model=model,
                    using_loader=using_data_loader,
                    use_index2sitename_dict=use_index2readname_dict,
                    writefile=predict_result_filename
                    )
            if self.model_type == "2d":
                self.Predict_2d_model_using(
                    model=model,
                    using_loader=using_data_loader,
                    use_index2sitename_dict=use_index2readname_dict,
                    writefile=predict_result_filename
                    )
            endType = endType_new


def main(args):
    dest = Path(args.predict_result_filename)
    inputs = [Path(x) for x in (args.using_signal_filename, args.model_path,
                               args.max_value_filename, args.min_value_filename)]
    for path in inputs:
        if not path.is_file():
            raise FileNotFoundError(str(path))
        if path.resolve() == dest.resolve():
            raise ValueError('Output path must differ from input paths')
    force = getattr(args, 'force', False)
    if dest.exists() and not force:
        raise FileExistsError(f'{dest} exists. Choose another output or use --force.')
    if not torch.cuda.is_available():
        raise RuntimeError('CUDA is unavailable. Check your Python environment and GPU allocation.')
    np.random.seed(123)
    torch.manual_seed(123)
    torch.cuda.set_device(0)
    torch.cuda.manual_seed(123)
    cudnn.benchmark = True
    cudnn.enabled = True
    pred = m6A_predication(args.model_path, args.model_type,
                           args.max_value_filename, args.min_value_filename)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=str(dest.parent)) as tmp:
        staged = Path(tmp) / 'predictions.tsv'
        with inputs[0].open() as src, staged.open('w') as out, torch.no_grad():
            pred.model_using(src, out)
        if not staged.stat().st_size:
            raise RuntimeError('No predictions generated. Check candidate rows and model input.')
        if force:
            os.replace(staged, dest)
        else:
            os.link(staged, dest)
    print(f'Predictions saved to {dest}', flush=True)


if __name__ == '__main__':
    main(cli_args)
