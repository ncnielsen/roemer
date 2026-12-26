"""The kernel text inside a file that the emulation gives to its compiler: without the header in front and the launchers behind."""
import re, sys
def split(cpp):
    a = cpp.index('static int nr_threads()'); a = cpp.index('\n', a) + 1
    b = cpp.index('\nextern "C" void nr_launch_') if '\nextern "C" void nr_launch_' in cpp else len(cpp)
    names = re.findall(r'extern "C" void nr_launch_(\w+)\(', cpp)
    return cpp[:a], cpp[a:b], cpp[b:], names
if __name__ == '__main__':
    h, s, l, n = split(open(sys.argv[1]).read()); open(sys.argv[2], 'w').write(s); print(len(s), n)
