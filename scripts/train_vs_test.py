import sys

def check_ids(file_train_id):
    '''extracts the ids from a file'''
    list_id_pdb=[]
    with open(file_train_id) as f:
        for line in f:
            id=line.rstrip()
            list_id_pdb.append(id)
    return set(list_id_pdb)

def erase_train(file_test_id,list_id_pdb,file_output="positive_domain.clean"):
    '''checks an id list and erases the line if it is present in the testing set, only works if partitioned as fasta files.
    It returns the clean testing set with the positive classification at the end marked as 1'''
    with open(file_test_id) as f_in ,  open(file_output,"w") as f_out:
        for line in f_in:
            #for each line checks if the id is in the id list of the training, 
            current_id=line.split("|")[1]
            if current_id not in list_id_pdb:
                #if not it writes it in the output file
                f_out.write(line.rstrip()+"\t1\n")

                


if __name__=="__main__":
    file_train_id=sys.argv[1]
    file_test_id=sys.argv[2]
    file_output=sys.argv[3]
    list_id_pdb=check_ids(file_train_id)
    print(list_id_pdb)
    erase_train(file_test_id,list_id_pdb,file_output)