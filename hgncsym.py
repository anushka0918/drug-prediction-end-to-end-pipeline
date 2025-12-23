import requests
import json

def fetch_hgnc_symbols(output_file="hgnc_proteins.txt"):
    url = "https://rest.genenames.org/fetch/status/Approved"
    headers = {"Accept": "application/json"}
    try:
        response = requests.get(url, headers=headers)
        if response.status_code == 200:
            data = response.json()
            symbols = [doc["symbol"] for doc in data["response"]["docs"]]
            with open(output_file, "w", encoding="utf-8") as f:
                for symbol in symbols:
                    f.write(symbol + "\n")
            print(f"✅ Saved {len(symbols)} HGNC symbols to {output_file}")
        else:
            print(f"❌ Failed to fetch HGNC symbols: {response.status_code}")
    except Exception as e:
        print(f"❌ Error fetching HGNC symbols: {e}")

if __name__ == "__main__":
    fetch_hgnc_symbols()