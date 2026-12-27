import json,sys
h=json.load(open(sys.argv[1]))['hits']['hits']; print(h[0]['metadata']['control_number'], h[0]['metadata']['titles'][0]['title'])
