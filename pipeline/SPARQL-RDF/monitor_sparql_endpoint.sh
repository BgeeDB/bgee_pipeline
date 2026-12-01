#!/bin/sh

code=$(curl -s -f -o /tmp/response.json -w '%{http_code}' \
        https://www.bgee.org/sparql/ \
        -H 'Accept: application/sparql-results+json' \
        --data-urlencode 'query=SELECT * WHERE { ?s ?p ?o } LIMIT 5')

if [ "$code" -ne 200 ]; then
    echo "HTTP $code" | mail -s 'Bgee SPARQL query cannot be done' sebastien.moretti@sib.swiss
    exit 1
fi

exit 0
