#!/usr/bin/env python3
from flask import Flask, request, jsonify, render_template, send_from_directory, send_file
from flask_cors import CORS
from pymongo import MongoClient
import re
import config
import os
import io
import zipfile

app = Flask(__name__)
CORS(app)

myclient = MongoClient("mongodb://" + config.mongodb_server + ":" + config.mongodb_port + "/") 
db = myclient["Antibodies"]
collection = db["json_files"]


#makes sure all values are cleaned of white spaces
def normalise_list(values):
	return[v.strip() for v in values if v]


#function to construct the glycos query. query = the dictionary that will be compared against the mongodb. glycosdic = the glycos dictionary from the search filters. chain = 'Heavy' or 'Light'
def glycos_query(query, glycosdic, chain):
	if not glycosdic:
		return

	potentialconfirmed = glycosdic.get('potentialconfirmed')
	links = glycosdic.get('links', [])
	boolean = glycosdic.get('bool', 'OR')

	if potentialconfirmed == 'both':
		categories = ['Potential', 'Confirmed']
	elif potentialconfirmed == 'Potential':
		categories = ['Potential']
	elif potentialconfirmed=='Confirmed':
		categories = ['Confirmed']
	else:
		return

	if not links:
		links = ['n', 'o']

	conditions = [] #empty array that the query will be added to

	for category in categories:
		for link in links:
			field = f'{chain}{category}{link.upper()}Glycos.Sequence'

			conditions.append({
				field: {
					'$exists': True,
					'$not': {
						'$regex': 'NONE',
						'$options': 'i'
						}
					}
				})

	if boolean == 'OR':
		query.setdefault('$and', []).append({
			'$or': conditions
		})

	elif boolean == 'AND':
		query.setdefault('$and', []).extend(conditions)

	elif boolean == 'NOT':
		query.setdefault('$and', []).append({
			'$nor': conditions
		})




#builds the search query from the filters
def build_query(filters):
	query = {}
	requests_names = [] #an array to build the queries for requests and antibody names, which are ORed with the rest of the query conditions

	glycos_query(query, filters.get('heavyglycosDic'), 'Heavy') #function to add any glycos info to the query
	glycos_query(query, filters.get('lightglycosDic'), 'Light')


	if filters.get('cdrSource'):
		cleaned = normalise_list(filters['cdrSource'])
		query['CDRSource.Value'] = {'$in': cleaned}

	if filters.get('heavyChainClass'):
		cleaned = normalise_list(filters['heavyChainClass'])
		query['HeavyChainClass.Value'] = {'$in': cleaned}
		print(cleaned)
	if filters.get('lightChainClass'):
		cleaned = normalise_list(filters['lightChainClass'])
		query['LightChainClass.Value'] = {'$in': cleaned}


	if filters.get('antibodySource'):
		sources = filters.get('antibodySource')
		cleaned_source = normalise_list(sources['values'])
		bool_key = '$or' if sources['bool'] == 'OR' else '$and'
		conditions = [] #empty array to add conditions to. 

		for source in cleaned_source:
			conditions.append(
				{'Format': {
					'$regex': r'\b' + source + r'\b',
					'$options': 'i'
				}
			})

		if conditions:
			query.setdefault('$and', []).append({
				bool_key: conditions
			})



	if filters.get('antibodyType'):
		types = filters.get('antibodyType')
		cleaned_type = normalise_list(types['values'])
		bool_key = '$or' if types['bool'] == 'OR' else '$and'
		conditions = []

		if len(types)>0:
			for type in cleaned_type:
				conditions.append(
					{'Format': {
						'$regex': r'\b' + type + r'\b',
						'$options': 'i'
					}
				})
			if conditions:
				query.setdefault('$and', []).append({
					bool_key: conditions
				})


	if filters.get('antibodySpecificity'):
		specs = filters.get('antibodySpecificity')
		cleaned_spec = normalise_list(specs['values'])
		bool_key = '$or' if specs['bool'] == 'OR' else '$and'
		conditions = []
		for spec in cleaned_spec:
			if spec == 'monospecific':
				conditions.append(
					{'Format': {
						'$not': {
							'$regex': 'specific',
							'$options': 'i'
						}
					}
				})
			else:
				conditions.append(
					{'Format': {
						'$regex': spec,
						'$options': 'i'
					}
				})
		if conditions:
			query.setdefault('$and', []).append({
				bool_key: conditions
			})			



	if filters.get('specialChain'):
		cleaned_chain = normalise_list(filters['specialChain'])
		conditions = []
		for chain in cleaned_chain:
			conditions.append(
				{'Format': {
					'$regex': r'\b' + chain + r'\b',
					'$options': 'i'
				}
			})

		if conditions:
			query.setdefault('$and', []).append({
				'$or': conditions
			})



	heavyptmdic = filters.get('heavyPTMDic')
	lightptmdic = filters.get('lightPTMDic')

	if len(heavyptmdic['values'])>0: #checks if user has actually selected anything in the ptm category, which would appear in the values field of the dictionary
		ptm_bool = heavyptmdic['bool']
		if ptm_bool == 'AND':
			query.setdefault('$and', []).extend(
				[{'HeavyConfirmedPTM.Type': value}
				 for value in heavyptmdic['values']]
			)
		elif ptm_bool == 'OR':
			query.setdefault('$and', []).append(
				{'HeavyConfirmedPTM.Type': {'$in': heavyptmdic['values']}}
			)		
		else:
			query.setdefault('$nor', []).append(
				{'HeavyConfirmedPTM.Type': {'$in': heavyptmdic['values']}}
			)			


	if len(lightptmdic['values'])>0:
		ptm_bool = lightptmdic['bool']
		if ptm_bool == 'AND':
			query.setdefault('$and', []).extend(
				[{'LightConfirmedPTM.Type': value}
				 for value in lightptmdic['values']]
			)
		elif ptm_bool == 'OR':
			query.setdefault('$and', []).append(
				{'LightConfirmedPTM.Type': {'$in': lightptmdic['values']}}
			)

		else:
			query.setdefault('$nor', []).append(
				{'LightConfirmedPTM.Type': {'$in': lightptmdic['values']}}
			)


	if filters.get('antigenDic'):
		antigenDic = filters.get('antigenDic')
		antigen_search = []

		if len(antigenDic['genes'])>0:
			cleaned_genes = normalise_list(antigenDic['genes'])
			for gene in cleaned_genes:
				antigen_search.append({'Antigen.Gene': {
						'$regex': re.escape(gene),
						'$options': 'i'	
					}		
				})

		if len(antigenDic['names'])>0:
			cleaned_names = normalise_list(antigenDic['names'])
			for name in cleaned_names:
				antigen_search.append({
					'$or': [
						{
							"Antigen.Name" : {
								"$regex": re.escape(name),
								"$options": "i"
							}
						}, 
						{
							"Antigen.Pseudonyms" : {
								"$regex": re.escape(name),
								"$options": "i"
							}
						}
					]
				})

		if len(antigenDic['species'])>0:
			cleaned_species = normalise_list(antigenDic['species'])

			if 'dog' in cleaned_species:
				cleaned_species.append('canine') #antigen species sometimes has dog and sometimes canine. this line ensures both results are returned.
			species_query = '^(' + '|'.join(cleaned_species) + ')\\b' #species_query means the first word in Antigen.Name from the database can be queried, because this describes the species
			query['Antigen.Name'] = {
				'$regex': species_query,
				'$options': 'i'
			}

		if len(antigen_search)>0:
			if antigenDic['bool'] == 'OR':
				query.setdefault('$and', []).append({
					'$or': antigen_search
				})
			else:
				query.setdefault('$and', []).extend(antigen_search)			



	if filters.get('antibody_name'):
		cleaned_names = normalise_list(filters.get('antibody_name'))
		name_query = '|'.join(cleaned_names)
		requests_names.append({
			'Antibody_name':{
				'$regex': name_query,
				'$options': 'i'
			}
		})


	if filters.get('requests'):
		cleaned_nums = normalise_list(filters.get('requests'))
		request_query = '|'.join(cleaned_nums)
		requests_names.append({
			'Request':{
				'$regex': request_query,
				'$options': 'i'
			}
		})

	if filters.get('ids'):
		cleaned_ids = normalise_list(filters.get('ids'))
		ids_query = '|'.join(cleaned_ids)
		requests_names.append({
			'ID':{
				'$regex': ids_query,
				'$options': 'i'
			}
		})
		requests_names.append({
			'ID without hyphens':{
				'$regex': ids_query,
				'$options': 'i'
			}
		})


	if filters.get('germlineDic'):
		germline_map = {
			'hc': 'HCGermline',
			'hj': 'HJGermline',
			'hv': 'HVGermline',
			'lc': 'LCGermline',
			'lj': 'LJGermline',
			'lv': 'LVGermline'
		} #map germline type in germlinedic to the field in the json


		germlineDic = filters.get('germlineDic')
		for germline in germlineDic:
			g_type = germline.get('type')
			species = germline.get('species', [])
			genes = germline.get('genes', [])
			germline_type = germline_map.get(g_type)
			germ_bool = germline['bool']

			germ_search = []

			if not germline_type:
				continue

			query[germline_type] = {'$exists': True}

			if species:
				species_query = '|'.join(species)

				germ_search.append({
					f'{germline_type}.Species' : {
					'$regex': species_query,
					'$options': 'i'
					}
				})

			if genes:
				cleaned_genes = normalise_list(genes)
				genes_query = '|'.join(re.escape(gene) for gene in cleaned_genes)
				print(genes_query)
				germ_search.append({
					f'{germline_type}.GeneID' : {
					'$regex': genes_query,
					'$options': 'i'
					}
				})

			if len(germ_search)==0:
				continue

			if germ_bool == 'OR':
				query.setdefault('$and', []).append({
					'$or': germ_search
				})
			else:
				query.setdefault('$and', []).extend(germ_search)



	mutationHDic = filters.get('mutationHDic')
	mutationLDic = filters.get('mutationLDic')


	if filters.get('bothMutations'): #user has selected for a mutation present, without specifying H or L, so they are ORed.
		if filters.get('bothMutations') == True:
			query.setdefault('$and', []).append({
				'$or': [
					{'Mutation': {'$exists': True}},
					{'MutationH': {'$exists': True}},
					{'MutationL': {'$exists': True}},
				]
			})
		else:
			query.setdefault('$and', []).append({
				'$and': [
					{'Mutation': {'$exists': False}},
					{'MutationH': {'$exists': False}},
					{'MutationL': {'$exists': False}},
				]
			})


	else:

		if mutationHDic['present'] == False:
			query['MutationH'] = {"$exists": False}


		if mutationHDic['present'] is True:
			mutationDic = filters.get('mutationHDic')
			query['MutationH'] = {"$exists": True}
			#results will exclude any value with a mutation

			#create array of the reasons selected in the search query
			reasons = mutationDic.get('reasons', [])

			#check if MutationH is selected for (no selected types assumes any mutation present is selected for)
			if len(reasons)>0:
				if mutationHDic['bool'] == 'OR':
					query['MutationH.Reason'] = {'$in': reasons}

				elif mutationHDic['bool'] == 'AND':
					query['MutationH.Reason'] = {'$all': reasons}

		if mutationLDic['present'] == False:
			query['MutationL'] = {"$exists": False}

		if mutationLDic['present'] is True:
			mutationDic = filters.get('mutationLDic')
			query['MutationL'] = {"$exists": True}

			#create array of the reasons selected in the search query
			reasons = mutationDic.get('reasons')

			if len(reasons)>0:
				if mutationLDic['bool'] == 'OR':
					query['MutationL.Reason'] = {'$in': reasons}

				elif mutationLDic['bool'] == 'AND':
					query['MutationL.Reason'] = {'$all': reasons}




	if requests_names:
		if len(query)>0:
			query.setdefault('$and', []).extend(requests_names)
		else:
			query = {'$or': requests_names}


	print(f'query with request {query}')


	return query


@app.route('/')
def home():
	return render_template('webtemplate.html')
	print('render')


@app.route('/download_txt/<request_number>', methods=['GET'])
def download_txt(request_number):

	filename = f"{request_number}.txt"
	directory = os.path.abspath(config.inn_data_dir)
	filepath = os.path.join(directory, filename)

	print("Request number:", request_number, flush=True)
	print("Directory:", directory, flush=True)
	print("File path:", filepath, flush=True)
	print("File exists:", os.path.isfile(filepath), flush=True)

	return send_from_directory(
		os.path.abspath(config.inn_data_dir),
		filename,
		as_attachment=True
	)

@app.route('/download_all_txt', methods=['POST'])
def download_all_txt():

	request_numbers = request.json.get('requests', [])
	directory = os.path.abspath(config.inn_data_dir)

	zip_buffer = io.BytesIO()

	with zipfile.ZipFile(zip_buffer, 'w', zipfile.ZIP_DEFLATED) as zip_file:

		for request_number in request_numbers:

			request_number = str(request_number)

			filename = f"{request_number}.txt"
			filepath = os.path.join(directory, filename)

			if os.path.isfile(filepath):
				zip_file.write(filepath, arcname=filename)
			else:
				print(f"File not found: {filename}")

	zip_buffer.seek(0)

	return send_file(
        zip_buffer,
			mimetype='application/zip',
			as_attachment=True,
			download_name='antibody_txt_files.zip'
	)



@app.route("/search", methods = ['POST'])
def search():
	filters = request.json
	query = build_query(filters)
	print(f'query: {query}')


	results = list(collection.find(query, {"_id": 0}))


	return jsonify(results)


if __name__== '__main__':
	print(app.url_map)
	app.run(debug=True, host=config.flask_ip, port=config.flask_port)
	print('ran')

