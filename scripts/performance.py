import sys
import numpy as np

def get_preds(fname):
    preds=[]
    fh=open(fname)
    for line in fh:
        v=line.rstrip().split("\t")
        # print(v[2])
        # preds.append([v[0],float(v[2]),int(v[3])])
        preds.append([v[0],float(v[1]),int(v[2])])
    return preds


def get_cm(preds,th=0.001):
    '''given a treshold iterates over the predictions and assigns them to a confusion matrix'''
    cm=np.zeros((2,2))
    n=len(preds)
    for k in range(n):
        j=0
        i=preds[k][2] #real class
        if preds[k][1]<=th: j=1 #prediction
        cm[i,j]=cm[i,j]+1
    return cm

def get_acc(cm):
    return (cm[0,0]+cm[1,1])/np.sum(cm)

def mcc(cm): 
    tp=cm[1,1]
    tn=cm[0,0]
    fp=cm[0,1]
    fn=cm[1,0]
    d=((tp+tn)*(tp+fn)*(tp+fp)*(tn+fn))
    mcc=(tp*tn-fp*fn)/np.sqrt(d)
    return mcc


if __name__=="__main__":
    print_cm=0
    if len(sys.argv)==4:
        print_cm=sys.argv[3]
    fname=sys.argv[1]
    th=float(sys.argv[2]) #this is the treshold, imported from the commandline 
    preds=get_preds(fname)
    cm=get_cm(preds,th)
    q2=get_acc(cm)
    mcc=mcc(cm)
    if print_cm=="--cm":
        print(f'TH: {th}, Q2: {q2}, MCC: {mcc}, TP: {cm[1,1]}, TN: {cm[0,0]}, FP: {cm[0,1]}, FN: {cm[1,0]}')
    else: 
        print(f'TH: {th}, Q2: {q2}, MCC: {mcc}')


