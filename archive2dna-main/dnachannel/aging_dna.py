import sys, file_handling, random

def random_err_rate(error_rate):
    if not isinstance(error_rate,list):
        return error_rate

    result= random.random()*100
    while not (error_rate[0] < result and result < error_rate[1]):
        result = random.random()*100
    return result

if len(sys.argv) < 3 :
    print('you must precise the number of copy and the error rate\nFILE_IN ERR_RATE N_COPY')
    exit()

params = {
    'number_copy': int(sys.argv[3]),
    'substitution_rate': float(sys.argv[2]),
    'insertion_rate': float(sys.argv[2]),
    'deletion_rate': float(sys.argv[2]),
    'outer_error_rate' : 0
    }


with open(sys.argv[1],'r') as file:
    # print('START AGING DNA')
    content = file.read().splitlines()

# print('delete random lines...')
content = file_handling.delete_lines(content,random_err_rate(params['outer_error_rate']))
new_content = []
for i in range(params['number_copy']):
    # print(f'corrupt and append {i+1}th file...')
    new_content += file_handling.inside_corruption(content,
    ['A','T','G','C'],
    random_err_rate(params['substitution_rate']),
    random_err_rate(params['insertion_rate']),
    random_err_rate(params['deletion_rate']))
# print('melange lines...')
file_handling.melange_lines(new_content)

output_file = str(random.randint(100000,999999))+".txt" if len(sys.argv) < 3 else sys.argv[2]
with open("result.txt",'w') as file_writer:
    # print('END')
    file_writer.write('\n'.join(new_content))





