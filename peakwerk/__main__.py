import sys

if sys.argv[1:2] == ["batch"]:
    from peakwerk.batch import main as batch_main

    sys.exit(batch_main(sys.argv[2:]))

from peakwerk.app import main

main()
